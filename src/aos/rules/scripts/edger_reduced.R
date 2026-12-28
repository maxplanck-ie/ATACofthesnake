suppressMessages(library("readr"))
source(file.path(snakemake@scriptdir, "edger_reduced_functions.R"))

mat = snakemake@input[['mat']]
samplesheet = snakemake@params[['samplesheet']]
edgeR_out = snakemake@output[['table']]
relevantsamples_out = snakemake@output[['samples']]
comparison_entry = snakemake@params[['comparison']]
comparison_name = snakemake@params[['comparison_name']]

samplesheet = read.table(samplesheet, row.names = 1, header = TRUE, stringsAsFactors = TRUE)
countmat <- read.csv(mat, sep = '\t', check.names = FALSE)
rownames(countmat) <- paste(countmat[, 1], countmat[, 2], countmat[, 3], sep = '|')
countmat <- countmat[-c(1:3)]

# Design given in the entry, or an additive design of all covariates.
design_string <- if (is.null(comparison_entry$design)) paste('~', paste(colnames(samplesheet), collapse = '+')) else comparison_entry$design
print(paste("Design for", comparison_name, ":", design_string))

res <- edger_reduced(countmat, samplesheet, design_string, comparison_entry$reduced)
write_lines(res$samples, relevantsamples_out)
write.table(res$table, file = edgeR_out, quote = FALSE, sep = '\t', row.names = FALSE)
