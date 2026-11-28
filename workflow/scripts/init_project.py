#!/usr/bin/env python3
"""Interactive init CLI that generates config.yaml / samples.tsv / contrasts.tsv.

Sample names come from the counts header. Conditions are defined by name and
assigned by sample number, contrasts are picked against a reference condition,
and everything is shown for review before any file is written. Re-running
offers the existing files as defaults.
"""
from __future__ import annotations

import argparse
import csv
import glob
import os
import re
import sys
from contextlib import contextmanager
from pathlib import Path

import pandas as pd
import yaml

from validate_config import (
    CONDITION_RE,
    ID_RE,
    SUPPORTED_CONFIG_SCHEMA,
    read_counts_header,
    validate_config,
)

try:
    import readline  # line editing + Tab completion for input()
except ImportError:
    readline = None

# PROJECT_ROOT env var lets the Docker wrapper point REPO_ROOT at the
# bind-mounted /project instead of the baked-in /app, so relative counts
# paths resolve against the host project dir. The config template is a
# pipeline asset that lives next to the script (/app in Docker, repo root
# native), so it's resolved separately from REPO_ROOT.
REPO_ROOT = Path(os.environ.get("PROJECT_ROOT") or Path(__file__).resolve().parents[2])
SCRIPT_ROOT = Path(__file__).resolve().parents[2]
CONFIG_TEMPLATE = SCRIPT_ROOT / "config" / "config.template.yaml"

SAMPLE_COLUMNS = ["sample", "condition", "replicate", "batch"]
CONTRAST_COLUMNS = ["contrast_id", "numerator", "denominator", "description"]

STAGES = [
    ("enrichment", "GSEA / ORA", "ORA's KEGG database queries KEGG REST"),
    ("tfea", "TFEA (CollecTRI)", "downloads regulons from OmniPath"),
    ("progeny", "PROGENy", "downloads the model from OmniPath"),
    ("cmap", "cMap (L2S2)", "queries the L2S2 web API"),
]

# Directories not worth scanning when auto-detecting inputs — pipeline
# outputs, envs, VCS, editor caches. If a user's counts file lives under one
# of these, they can still type the path.
_SCAN_SKIP_DIRS = {".snakemake", ".git", ".github", "results", "work", ".venv",
                   "node_modules", "__pycache__", ".cache", ".ipynb_checkpoints"}


# --- prompt primitives -----------------------------------------------------

def prompt(message: str, default: str | None = None, optional: bool = False) -> str:
    suffix = f" [{default}]" if default else ""
    while True:
        answer = input(f"{message}{suffix}: ").strip()
        if optional and answer == "-":
            return ""
        if answer:
            return answer
        if default:
            return default
        if optional:
            return ""
        print("  (required)")


def prompt_matching(message: str, pattern: re.Pattern, default: str | None = None) -> str:
    while True:
        answer = prompt(message, default=default)
        if pattern.fullmatch(answer):
            return answer
        print(f"  must match {pattern.pattern} (letters, digits, '_' or '.')")


def confirm(message: str, default: bool = True) -> bool:
    hint = "Y/n" if default else "y/N"
    while True:
        answer = input(f"{message} [{hint}]: ").strip().lower()
        if not answer:
            return default
        if answer in ("y", "yes", "n", "no"):
            return answer.startswith("y")
        print("  answer y or n")


def menu(message: str, keys: list[str]) -> str:
    """Single-key action prompt; Enter selects the empty-string key."""
    while True:
        answer = input(f"{message}: ").strip().lower()
        if answer in keys:
            return answer
        print(f"  enter one of: {', '.join(k or 'Enter' for k in keys)}")


def parse_picks(answer: str, n: int) -> list[int] | None:
    """'1-3,7' or '1 3' -> 0-based indices; None if empty or anything is outside 1..n."""
    picks: list[int] = []
    for token in filter(None, re.split(r"[,\s]+", answer.strip())):
        lo, sep, hi = token.partition("-")
        if not lo.isdigit() or (sep and not hi.isdigit()):
            return None
        start, end = int(lo), int(hi) if sep else int(lo)
        if not 1 <= start <= end <= n:
            return None
        picks.extend(range(start - 1, end))
    return list(dict.fromkeys(picks)) or None


def format_ranges(indices: list[int]) -> str:
    """0-based [3, 4, 5, 8] -> '4-6,9'."""
    spans: list[list[int]] = []
    for i in sorted(indices):
        if spans and spans[-1][1] == i:
            spans[-1][1] = i + 1
        else:
            spans.append([i, i + 1])
    return ",".join(f"{a + 1}" if b - a == 1 else f"{a + 1}-{b}" for a, b in spans)


def print_numbered(items: list[str]) -> None:
    labels = [f"[{i}] {item}" for i, item in enumerate(items, 1)]
    width = max(map(len, labels)) + 3
    ncols = max(1, 78 // width)
    nrows = -(-len(labels) // ncols)
    for r in range(nrows):
        cells = [labels[r + c * nrows] for c in range(ncols) if r + c * nrows < len(labels)]
        print("  " + "".join(cell.ljust(width) for cell in cells).rstrip())


@contextmanager
def path_completion():
    if readline is None:
        yield
        return

    def complete(text: str, state: int):
        matches = sorted(glob.glob(os.path.expanduser(text) + "*"))
        matches = [m + "/" if os.path.isdir(m) else m for m in matches]
        return matches[state] if state < len(matches) else None

    readline.set_completer_delims(" \t\n")
    readline.set_completer(complete)
    # macOS ships libedit, which ignores the GNU readline binding syntax.
    if "libedit" in (readline.__doc__ or ""):
        readline.parse_and_bind("bind ^I rl_complete")
    else:
        readline.parse_and_bind("tab: complete")
    try:
        yield
    finally:
        readline.set_completer(None)


def header(step: str, title: str) -> None:
    label = f"{step} {title}" if step else title
    print(f"\n── {label} " + "─" * max(0, 62 - len(label)))


def print_table(rows: list[dict], columns: list[str], indent: str = "  ") -> None:
    widths = {c: max(len(c), *(len(str(r[c])) for r in rows)) for c in columns}
    print(indent + "  ".join(c.ljust(widths[c]) for c in columns))
    for r in rows:
        print(indent + "  ".join(str(r[c]).ljust(widths[c]) for c in columns))


# --- input discovery -------------------------------------------------------

def _walk_limited(root: Path, max_depth: int = 4):
    root_resolved = root.resolve()
    for dirpath, dirnames, filenames in os.walk(root_resolved):
        rel = Path(dirpath).relative_to(root_resolved)
        depth = 0 if rel == Path(".") else len(rel.parts)
        if depth >= max_depth:
            dirnames[:] = []
            continue
        dirnames[:] = [d for d in dirnames
                       if d not in _SCAN_SKIP_DIRS and not d.startswith(".")]
        yield Path(dirpath), dirnames, filenames


def suggest_counts(root: Path) -> list[Path]:
    nfcore_name = "salmon.merged.gene_counts_length_scaled.tsv"
    primary: list[Path] = []
    fallback: list[Path] = []
    for dirpath, _, filenames in _walk_limited(root):
        for fn in filenames:
            if fn == nfcore_name:
                primary.append(dirpath / fn)
            elif "gene_counts" in fn and fn.endswith(".tsv"):
                fallback.append(dirpath / fn)
    return primary + fallback


def suggest_dirs(root: Path, name: str) -> list[Path]:
    return [dirpath / name for dirpath, dirnames, _ in _walk_limited(root) if name in dirnames]


def portable(path: Path) -> str:
    """Relative to the project root when inside it, so the config survives a move."""
    try:
        return str(path.resolve().relative_to(REPO_ROOT.resolve()))
    except ValueError:
        return str(path)


def prompt_path(message: str, candidates: list[Path], default: str | None,
                kind: str, optional: bool = False) -> str:
    rels = [portable(p) for p in candidates]
    if rels:
        print("  Found:")
        for i, r in enumerate(rels, 1):
            print(f"    [{i}] {r}")
    hint = "number or path, Tab completes" + (", '-' to skip" if optional else "")
    default = default or (rels[0] if rels else None)
    with path_completion():
        while True:
            answer = prompt(f"{message} ({hint})", default=default, optional=optional)
            if not answer:
                return ""
            if answer.isdigit() and 1 <= int(answer) <= len(rels):
                return rels[int(answer) - 1]
            path = Path(answer).expanduser()
            if (kind == "file" and path.is_file()) or (kind == "dir" and path.is_dir()):
                return portable(path)
            print(f"  no {kind} at {answer}")
            if answer == default:
                default = None


def counts_problem(counts_header: list[str]) -> str | None:
    if counts_header[:2] != ["gene_id", "gene_name"]:
        return "first two columns must be gene_id and gene_name"
    samples = counts_header[2:]
    if not samples:
        return "no sample columns after gene_id / gene_name"
    bad = [s for s in samples if not ID_RE.fullmatch(s)]
    if bad:
        return f"sample names must match {ID_RE.pattern}: {', '.join(bad)}"
    dupes = sorted({s for s in samples if samples.count(s) > 1})
    if dupes:
        return f"duplicate sample columns: {', '.join(dupes)}"
    return None


# --- steps -----------------------------------------------------------------

def load_existing_config(path: Path) -> dict:
    # Prefer the user's existing config (re-running init preserves prior values);
    # fall back to the committed template for a first-time run.
    source = path if path.exists() else CONFIG_TEMPLATE
    with source.open() as f:
        return prune_to_schema(yaml.safe_load(f), SUPPORTED_CONFIG_SCHEMA)


def prune_to_schema(value, schema):
    if isinstance(schema, dict) and isinstance(value, dict):
        return {
            key: prune_to_schema(value[key], child_schema)
            for key, child_schema in schema.items()
            if key in value
        }
    if isinstance(schema, list) and isinstance(value, list):
        child_schema = schema[0]
        return [prune_to_schema(item, child_schema) for item in value]
    return value


def read_rows(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(newline="") as f:
        return [{k: (v or "").strip() for k, v in row.items() if k} for row in csv.DictReader(f, delimiter="\t")]


def collect_project(cfg: dict) -> None:
    header("[1/5]", "Project")
    proj = cfg.setdefault("project", {})
    proj["name"] = prompt("Project name", default=proj.get("name") or REPO_ROOT.name)
    proj["analyst"] = prompt("Analyst", default=proj.get("analyst"))
    print("  Experiment details appear on the report cover only. Enter skips, '-' clears.")
    exp = proj.get("experiment") or {}
    for key, label in [("cell_line", "Cell line"), ("compound", "Compound / treatment"),
                       ("dose", "Dose (e.g. 10 uM)"), ("duration", "Duration (e.g. 24 h)"),
                       ("notes", "Notes")]:
        exp[key] = prompt(f"  {label}", default=exp.get(key) or None, optional=True)
    proj["experiment"] = exp


def collect_inputs(cfg: dict, counts_override: Path | None) -> list[str]:
    header("[2/5]", "Inputs")
    inp = cfg.setdefault("input", {})
    if counts_override:
        inp["counts_tsv"] = portable(counts_override)
        print(f"Counts: {inp['counts_tsv']}")
    while True:
        if not counts_override:
            inp["counts_tsv"] = prompt_path(
                "Counts TSV (nf-core salmon.merged.gene_counts_length_scaled.tsv)",
                suggest_counts(REPO_ROOT), inp.get("counts_tsv"), kind="file",
            )
        counts_header = read_counts_header(Path(inp["counts_tsv"]))
        problem = counts_problem(counts_header)
        if problem is None:
            break
        print(f"  {inp['counts_tsv']}: {problem}")
        if counts_override:
            raise SystemExit(1)
        inp["counts_tsv"] = ""
    sample_ids = counts_header[2:]
    preview = ", ".join(sample_ids[:4]) + (", …" if len(sample_ids) > 4 else "")
    print(f"  → {len(sample_ids)} samples: {preview}")

    inp["multiqc_data_dir"] = prompt_path(
        "MultiQC data directory", suggest_dirs(REPO_ROOT, "multiqc_report_data"),
        inp.get("multiqc_data_dir"), kind="dir", optional=True,
    )
    inp["nfcore_pipeline_info_dir"] = prompt_path(
        "nf-core pipeline_info directory", suggest_dirs(REPO_ROOT, "pipeline_info"),
        inp.get("nfcore_pipeline_info_dir"), kind="dir", optional=True,
    )
    return sample_ids


def groups_of(rows: list[dict]) -> dict[str, list[str]]:
    groups: dict[str, list[str]] = {}
    for r in rows:
        groups.setdefault(r["condition"], []).append(r["sample"])
    return groups


def assign_conditions(sample_ids: list[str]) -> dict[str, str]:
    print("Define conditions one at a time: a name, then its sample numbers (e.g. 1-3,7).")
    assigned: dict[int, str] = {}
    while len(assigned) < len(sample_ids):
        remaining = format_ranges([i for i in range(len(sample_ids)) if i not in assigned])
        name = prompt_matching(f"Condition {len(set(assigned.values())) + 1} name", CONDITION_RE)
        while True:
            # Offering "all remaining" only after the first condition keeps a stray
            # Enter from lumping every sample into one group.
            answer = prompt(f"  Samples for {name}", default=remaining if assigned else None)
            picks = parse_picks(answer, len(sample_ids))
            if picks and not any(p in assigned for p in picks):
                break
            print(f"  enter unassigned sample numbers (remaining: {remaining})")
        for p in picks:
            assigned[p] = name
    return {sample_ids[i]: condition for i, condition in assigned.items()}


def collect_samples(sample_ids: list[str], existing: list[dict]) -> list[dict]:
    header("[3/5]", "Samples")
    print_numbered(sample_ids)
    print()
    previous = {r.get("sample"): r for r in existing}
    if set(sample_ids) == set(previous) and all(
        CONDITION_RE.fullmatch(previous[s].get("condition", "")) for s in sample_ids
    ):
        conditions = {s: previous[s]["condition"] for s in sample_ids}
        batches = {s: previous[s].get("batch") or "1" for s in sample_ids}
        print("Conditions from the existing samples.tsv:")
    else:
        conditions = assign_conditions(sample_ids)
        batches = dict.fromkeys(sample_ids, "1")

    while True:
        rows = [{"sample": s, "condition": conditions[s], "batch": batches[s]} for s in sample_ids]
        groups = groups_of(rows)
        for cond, members in groups.items():
            numbers = format_ranges([sample_ids.index(m) for m in members])
            print(f"  {cond:<20} n={len(members):<3} [{numbers}]")
        if len(groups) < 2:
            print("  At least two conditions are needed for a contrast; define them again.")
        else:
            if min(len(m) for m in groups.values()) < 2:
                print("  Note: a condition with n=1 has no replicates; its DE results will be weak.")
            if menu("Enter = accept · e = define again", ["", "e"]) == "":
                break
        conditions = assign_conditions(sample_ids)

    collect_batches(rows)
    counter: dict[str, int] = {}
    for r in rows:
        counter[r["condition"]] = counter.get(r["condition"], 0) + 1
        r["replicate"] = str(counter[r["condition"]])
    return [{c: r[c] for c in SAMPLE_COLUMNS} for r in rows]


def collect_batches(rows: list[dict]) -> None:
    batches = sorted({r["batch"] for r in rows})
    current = "one batch" if len(batches) == 1 else f"{len(batches)} batches ({', '.join(batches)})"
    print(f"\nBatch: currently {current}. Only set batches if libraries were prepared or "
          "sequenced in separate runs; DESeq2 then adjusts for them (~ batch + condition).")
    action = menu("Enter = keep · 1 = single batch · r = replicate number is the batch "
                  "· e = assign per sample", ["", "1", "r", "e"])
    if action == "1":
        for r in rows:
            r["batch"] = "1"
    elif action == "r":
        counter: dict[str, int] = {}
        for r in rows:
            counter[r["condition"]] = counter.get(r["condition"], 0) + 1
            r["batch"] = str(counter[r["condition"]])
    elif action == "e":
        print("  Enter keeps the shown batch.")
        for r in rows:
            r["batch"] = prompt(f"  {r['sample']}", default=r["batch"])


def make_contrast(numerator: str, denominator: str) -> dict:
    return {
        "contrast_id": f"{numerator}_vs_{denominator}",
        "numerator": numerator,
        "denominator": denominator,
        "description": f"{numerator} vs {denominator}",
    }


def collect_contrasts(conditions: list[str], existing: list[dict]) -> list[dict]:
    header("[4/5]", "Contrasts")
    reusable = [
        {c: r.get(c, "") for c in CONTRAST_COLUMNS} for r in existing
        if r.get("numerator") in conditions and r.get("denominator") in conditions
        and r.get("numerator") != r.get("denominator") and ID_RE.fullmatch(r.get("contrast_id", ""))
    ]
    if reusable and len(reusable) == len(existing):
        print("Contrasts from the existing contrasts.tsv:")
        for r in reusable:
            print(f"  {r['contrast_id']}  ({r['numerator']} vs {r['denominator']})")
        if menu("Enter = keep · n = define new", ["", "n"]) == "":
            return reusable

    print("Conditions:")
    for i, c in enumerate(conditions, 1):
        print(f"  [{i}] {c}")
    while True:
        picks = parse_picks(prompt("Reference (denominator) condition number"), len(conditions))
        if picks and len(picks) == 1:
            break
        print("  enter one condition number")
    reference = conditions[picks[0]]
    others = [c for c in conditions if c != reference]

    if len(others) == 1:
        numerators = others
    else:
        listing = ", ".join(f"{conditions.index(c) + 1}={c}" for c in others)
        while True:
            answer = prompt(f"Compare which against {reference}? ({listing}; Enter = all)",
                            optional=True)
            if not answer:
                numerators = others
                break
            picks = parse_picks(answer, len(conditions))
            if picks and all(conditions[p] != reference for p in picks):
                numerators = [conditions[p] for p in picks]
                break
            print("  enter condition numbers other than the reference")
    contrasts = [make_contrast(n, reference) for n in numerators]
    for c in contrasts:
        print(f"  + {c['contrast_id']}")

    while True:
        answer = prompt("Extra contrast as numerator:denominator numbers (e.g. 1:2), "
                        "Enter to finish", optional=True)
        if not answer:
            return contrasts
        parts = answer.split(":")
        picks = [parse_picks(p, len(conditions)) for p in parts] if len(parts) == 2 else []
        if len(picks) != 2 or not all(p and len(p) == 1 for p in picks) or picks[0] == picks[1]:
            print("  format: two different condition numbers, e.g. 1:2")
            continue
        contrast = make_contrast(conditions[picks[0][0]], conditions[picks[1][0]])
        if contrast["contrast_id"] in {c["contrast_id"] for c in contrasts}:
            print("  already added")
            continue
        contrasts.append(contrast)
        print(f"  + {contrast['contrast_id']}")


def collect_stages(cfg: dict) -> None:
    header("[5/5]", "Analysis stages")
    while True:
        for i, (key, label, network) in enumerate(STAGES, 1):
            state = "on " if cfg[key]["enabled"] else "off"
            print(f"  [{i}] {state}  {label:<18} {network}")
        answer = prompt("Toggle by number (e.g. 2,4), Enter = keep", optional=True)
        if not answer:
            return
        picks = parse_picks(answer, len(STAGES))
        if picks is None:
            print("  enter stage numbers")
            continue
        for p in picks:
            key = STAGES[p][0]
            cfg[key]["enabled"] = not cfg[key]["enabled"]


def review(cfg: dict, samples: list[dict], contrasts: list[dict]) -> None:
    header("", "Review")
    inp = cfg["input"]
    multi_batch = len({r["batch"] for r in samples}) > 1
    enabled = [label for key, label, _ in STAGES if cfg[key]["enabled"]]
    print(f"Project   {cfg['project']['name']} · {cfg['project']['analyst']}")
    print(f"Counts    {inp['counts_tsv']}")
    print(f"MultiQC   {inp['multiqc_data_dir'] or '—'}")
    print(f"nf-core   {inp['nfcore_pipeline_info_dir'] or '—'}")
    print(f"Design    ~ {'batch + ' if multi_batch else ''}condition")
    print(f"Stages    DE{''.join(', ' + s for s in enabled)}")
    print("\nSamples")
    print_table(samples, SAMPLE_COLUMNS)
    print("\nContrasts")
    print_table(contrasts, ["contrast_id", "numerator", "denominator"])


def write_tsv(path: Path, rows: list[dict], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description="Interactive project init")
    parser.add_argument("--config", type=Path, default=REPO_ROOT / "config" / "config.yaml")
    parser.add_argument("--samples", type=Path, default=REPO_ROOT / "config" / "samples.tsv")
    parser.add_argument("--contrasts", type=Path, default=REPO_ROOT / "config" / "contrasts.tsv")
    parser.add_argument("--counts", type=Path, help="Counts TSV; skips the counts prompt")
    args = parser.parse_args()
    for name in ("config", "samples", "contrasts", "counts"):
        if getattr(args, name) is not None:
            setattr(args, name, getattr(args, name).resolve())
    # Paths in config.yaml are relative to the project root, which is also where
    # Snakemake runs; working from there keeps prompts, Tab completion and the
    # written paths consistent.
    os.chdir(REPO_ROOT)

    cfg = load_existing_config(args.config)
    print("Bulk RNA-seq project setup. Enter accepts the value in [brackets]; "
          "Ctrl-C quits without writing.")
    collect_project(cfg)
    sample_ids = collect_inputs(cfg, args.counts)
    cfg["input"]["samples_tsv"] = portable(args.samples)
    cfg["input"]["contrasts_tsv"] = portable(args.contrasts)
    samples = collect_samples(sample_ids, read_rows(args.samples))
    conditions = list(dict.fromkeys(r["condition"] for r in samples))
    contrasts = collect_contrasts(conditions, read_rows(args.contrasts))
    collect_stages(cfg)

    # Every typed field was checked as it was entered; this is the same check the
    # Snakefile runs, kept as the last gate before anything is written.
    try:
        validate_config(cfg, pd.DataFrame(samples), pd.DataFrame(contrasts),
                        read_counts_header(Path(cfg["input"]["counts_tsv"])))
    except ValueError as exc:
        print(f"\n{exc}\nNothing written.")
        return 1

    review(cfg, samples, contrasts)
    targets = [args.config, args.samples, args.contrasts]
    overwriting = [portable(p) for p in targets if p.exists()]
    note = f" (overwrites {', '.join(overwriting)})" if overwriting else ""
    if not confirm(f"\nWrite {', '.join(portable(p) for p in targets)}{note}?"):
        print("Nothing written.")
        return 1

    args.config.parent.mkdir(parents=True, exist_ok=True)
    with args.config.open("w") as f:
        yaml.safe_dump(cfg, f, sort_keys=False, default_flow_style=False, allow_unicode=True)
    write_tsv(args.samples, samples, SAMPLE_COLUMNS)
    write_tsv(args.contrasts, contrasts, CONTRAST_COLUMNS)
    print("Done.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (KeyboardInterrupt, EOFError):
        print("\nAborted. Nothing written.")
        sys.exit(130)
