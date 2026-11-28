log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "message")
sink(log_con, type = "output")

suppressPackageStartupMessages(library(msigdbr))

# Fetched once per run: msigdbr downloads its database on first use, and the
# per-contrast gsea/ora jobs racing on that download corrupted the cached file.
fetch <- function(id) {
  parts <- strsplit(id, ":", fixed = TRUE)[[1]]
  m <- msigdbr(
    species = "Homo sapiens",
    collection = parts[1],
    subcollection = if (length(parts) > 1) paste(parts[-1], collapse = ":") else NULL
  )
  data.frame(collection = id, gs_name = m$gs_name,
             gene_symbol = m$gene_symbol, ensembl_gene = m$ensembl_gene)
}

gene_sets <- do.call(rbind, lapply(unlist(snakemake@params[["collections"]]), fetch))
saveRDS(gene_sets, snakemake@output[[1]])
