log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "message")
sink(log_con, type = "output")

suppressPackageStartupMessages({
  library(quarto)
  library(yaml)
})

template_path <- snakemake@input[["template"]]
html_out      <- snakemake@output[["html"]]

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
template_src <- normalizePath(template_path, winslash = "/", mustWork = TRUE)

# Quarto writes its sidecar (template.html, .quarto/, template_files/, etc.)
# next to the input. In Docker the baked template lives under /app/report,
# which is owned by mambauser — after the entrypoint drops to the host UID
# it becomes read-only, so rendering in place fails. Stage the report dir
# into a writable location under the output tree before rendering.
template_src_dir <- dirname(template_src)
stage_root       <- file.path(dirname(snakemake@output[["html"]]), "_render")
stage_report     <- file.path(stage_root, basename(template_src_dir))
unlink(stage_root, recursive = TRUE, force = TRUE)
dir.create(stage_report, showWarnings = FALSE, recursive = TRUE)
file.copy(list.files(template_src_dir, full.names = TRUE, all.files = TRUE,
                     no.. = TRUE),
          stage_report, recursive = TRUE)
template_abs <- normalizePath(file.path(stage_report, basename(template_src)),
                              winslash = "/", mustWork = TRUE)

# Snakemake's `@config` is the merged configuration (base configfile + any
# `--configfile` overrides + `--config` flags). Write it to a temp YAML so the
# Quarto template sees the exact config that drove the run, regardless of
# which `--configfile` was passed.
dir.create(dirname(html_out), showWarnings = FALSE, recursive = TRUE)
merged_cfg_path <- file.path(dirname(html_out), "_merged_config.yaml")
yaml::write_yaml(as.list(snakemake@config), merged_cfg_path)
config_abs <- normalizePath(merged_cfg_path, winslash = "/", mustWork = TRUE)

message(sprintf("render_report: project_root=%s", project_root))
message(sprintf("render_report: template=%s", template_abs))
message(sprintf("render_report: config=%s", config_abs))

quarto::quarto_render(
  input          = template_abs,
  execute_params = list(config_path = config_abs, project_root = project_root),
  quiet          = FALSE
)
file.copy(sub("\\.qmd$", ".html", template_abs), html_out, overwrite = TRUE)
message(sprintf("render_report: wrote %s", html_out))

unlink(stage_root, recursive = TRUE, force = TRUE)
