log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "message")
sink(log_con, type = "output")

pkgs <- unlist(snakemake@params[["packages"]])

versions <- data.frame(
  package = c("R", pkgs),
  version = c(
    paste(R.version$major, R.version$minor, sep = "."),
    vapply(pkgs, function(p) as.character(packageVersion(p)), character(1))
  )
)
write.table(versions, snakemake@output[[1]], sep = "\t", quote = FALSE, row.names = FALSE)
