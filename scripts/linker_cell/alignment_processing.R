library(rtracklayer)
library(tximport)
library(dplyr)
library(DESeq2)
gtf <- import("~/cell_migration/data/linker_cell/ref/Caenorhabditis_elegans.WBcel235.110.gtf")

tx2gene <- unique(data.frame(
  transcript_id = gtf$transcript_id,
  gene_id = gtf$gene_id
))

tx2gene <- na.omit(tx2gene)


files <- c(
  linker_cell = "~/cell_migration/data/linker_cell/alignment/salmon_quant_linker/quant.sf",
  pool_cell   = "~/cell_migration/data/linker_cell/alignment/salmon_quant_pool/quant.sf"
)

txi <- tximport(files,
                type = "salmon",
                tx2gene = tx2gene,
                countsFromAbundance = "lengthScaledTPM")

counts_df <- as.data.frame(txi$counts)

counts_df %>%
  arrange(desc(pool_cell)) %>%
  head(20)
write.csv(counts_df, "linker_pool_gene_counts.csv")
