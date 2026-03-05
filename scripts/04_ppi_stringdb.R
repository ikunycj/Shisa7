suppressPackageStartupMessages({
  library(optparse)
  library(tidyverse)
  library(STRINGdb)
})

option_list <- list(
  make_option(c("--gene_list_csv"), type="character"),
  make_option(c("--out_dir"), type="character"),
  make_option(c("--score"), type="integer", default=400)
)
opt <- parse_args(OptionParser(option_list=option_list))
dir.create(opt$out_dir, showWarnings=FALSE, recursive=TRUE)

genes <- read.csv(opt$gene_list_csv)$gene %>% unique()

string_db <- STRINGdb$new(version="11.5", species=9606, score_threshold=opt$score)
df <- data.frame(gene=genes)
mapped <- string_db$map(df, "gene", removeUnmappedRows=TRUE)

ppi <- string_db$get_interactions(mapped$STRING_id)
write.table(ppi, file=file.path(opt$out_dir, "string_ppi.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)

cat("OK: PPI fetched.\n")
