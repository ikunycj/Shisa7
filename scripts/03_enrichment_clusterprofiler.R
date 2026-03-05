suppressPackageStartupMessages({
  library(optparse)
  library(tidyverse)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

option_list <- list(
  make_option(c("--deg_tsv"), type="character"),
  make_option(c("--out_dir"), type="character"),
  make_option(c("--padj"), type="double", default=0.05),
  make_option(c("--top_n"), type="integer", default=20)
)
opt <- parse_args(OptionParser(option_list=option_list))
dir.create(opt$out_dir, showWarnings=FALSE, recursive=TRUE)

deg <- read.delim(opt$deg_tsv)
sig <- deg %>% filter(!is.na(padj), padj < opt$padj)

entrez <- bitr(sig$gene, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)
gene_list <- unique(entrez$ENTREZID)

ego <- enrichGO(gene=gene_list, OrgDb=org.Hs.eg.db, keyType="ENTREZID",
                ont="BP", pAdjustMethod="BH", qvalueCutoff=opt$padj, readable=TRUE)

ekegg <- enrichKEGG(gene=gene_list, organism="hsa", pAdjustMethod="BH", qvalueCutoff=opt$padj)

write.table(as.data.frame(ego) %>% head(opt$top_n),
            file=file.path(opt$out_dir, "go_bp_top.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)
write.table(as.data.frame(ekegg) %>% head(opt$top_n),
            file=file.path(opt$out_dir, "kegg_top.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)

cat("OK: enrichment finished.\n")
