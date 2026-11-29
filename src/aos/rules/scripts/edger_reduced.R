# .libPaths(R.home("library"))
suppressMessages(library("readr"))
source(file.path(snakemake@scriptdir, "edger_reduced_functions.R"))

mat = snakemake@input[['mat']]
samplesheet = snakemake@params[['samplesheet']]
edgeR_out = snakemake@output[['table']]
relevantsamples_out = snakemake@output[['samples']]
comparison_entry = snakemake@params[['comparison']]
comparison_name = snakemake@params[['comparison_name']]

# read samplesheet
samplesheet = read.table(
    samplesheet,
    row.names = 1,
    header=TRUE,
    stringsAsFactors=TRUE
)
print("Column classes in samplesheet:")
print(sapply(samplesheet, class))
# read in count matrix.
countmat <- read.csv(mat, sep='\t')
rows <- paste(countmat[,1],countmat[,2], countmat[,3], sep='|')
countmat <- countmat[-c(1:3)]
rownames(countmat) <- rows
# make sure the columns of count matrix are equal to the rows of the samplesheet.
countmat <- countmat[, rownames(samplesheet)]

# Design
## Either design is present in the comparison_entry, or we default to additive design of all covariates.
if (!is.null(comparison_entry$design)) {
    formula <- as.formula(comparison_entry$design)
    print(paste("Design for", comparison_name, " given in entry: ", paste(deparse(formula), collapse = "")))
} else {
    formula <- as.formula(
        paste('~',paste(colnames(samplesheet),collapse='+') )
    )
    print(paste("Design for", comparison_name, " not given in entry. Defaulting to: ", paste(deparse(formula), collapse = "")))
}

# Run edgeR.
res <- edger_reduced(countmat, samplesheet, formula, comparison_entry$reduced)
write_lines(res$samples, relevantsamples_out, sep='\n')
write.table(
    res$table,
    file=edgeR_out,
    quote=FALSE,
    sep='\t',
    row.names=FALSE
)
