suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
  library(tidyverse)
})

option_list <- list(
  make_option(c("--counts"), type="character"),
  make_option(c("--meta"), type="character"),
  make_option(c("--out_dir"), type="character"),
  make_option(c("--label_col"), type="character", default="label"),
  make_option(c("--sample_col"), type="character", default="sample_id"),
  make_option(c("--pos_label"), type="character", default="heroin")
)
opt <- parse_args(OptionParser(option_list=option_list))

dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

counts <- read.delim(opt$counts, check.names = FALSE)
meta <- read.delim(opt$meta)

gene_col <- colnames(counts)[1]
rownames(counts) <- counts[[gene_col]]
counts[[gene_col]] <- NULL

counts <- counts[, meta[[opt$sample_col]]]

# basic filtering: keep genes with at least 10 counts in >= 20% samples
keep <- rowSums(counts >= 10) >= ceiling(ncol(counts) * 0.2)
counts_f <- counts[keep, ]

meta[[opt$label_col]] <- factor(meta[[opt$label_col]])
dds <- DESeqDataSetFromMatrix(countData = as.matrix(counts_f),
                              colData = meta,
                              design = as.formula(paste0("~", opt$label_col)))

dds <- DESeq(dds)

levels_lab <- levels(meta[[opt$label_col]])
if (!(opt$pos_label %in% levels_lab)) stop("pos_label not found in label levels")
neg_label <- setdiff(levels_lab, opt$pos_label)[1]

res <- results(dds, contrast = c(opt$label_col, opt$pos_label, neg_label))
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene") %>%
  arrange(padj)

vsd <- vst(dds, blind=FALSE)
norm_mat <- assay(vsd) %>% as.data.frame() %>% rownames_to_column("gene")

write.table(res_df, file=file.path(opt$out_dir, "deseq2_results.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)
write.table(norm_mat, file=file.path(opt$out_dir, "vst_norm.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)

cat("OK: DESeq2 finished.\n")
