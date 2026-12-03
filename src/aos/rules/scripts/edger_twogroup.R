suppressMessages(library("readr"))
suppressMessages(library("edgeR"))

mat = snakemake@input[['mat']]
samplesheet = snakemake@params[['samplesheet']]
edgeR_out = snakemake@output[['table']]
relevantsamples_out = snakemake@output[['samples']]
comparison_entry = snakemake@params[['comparison']]
comparison_name = snakemake@params[['comparison_name']]

# Rows of df matching every covariate: level(s) of a group spec.
build_mask <- function(df, spec) {
  m <- rep(TRUE, nrow(df))
  for (covar in names(spec)) {
    # as.character: numeric and string levels from YAML alike.
    m <- m & (as.character(df[[covar]]) %in% as.character(spec[[covar]]))
  }
  m
}

samplesheet = read.table(samplesheet, row.names = 1, header = TRUE, stringsAsFactors = TRUE)
countmat <- read.csv(mat, sep = '\t', check.names = FALSE)
rownames(countmat) <- paste(countmat[, 1], countmat[, 2], countmat[, 3], sep = '|')
countmat <- countmat[-c(1:3)]

# Design given in the entry, or an additive design of all covariates.
design_string <- if (is.null(comparison_entry$design)) paste('~', paste(colnames(samplesheet), collapse = '+')) else comparison_entry$design
formula <- as.formula(design_string)
print(paste("Design for", comparison_name, ":", design_string))
# The entry holds type, design (optional) and two groups.
group_names <- setdiff(names(comparison_entry), c("type", "design"))
group_specs <- comparison_entry[group_names]
covariates <- union(all.vars(formula), unlist(lapply(group_specs, names)))
# Samples with missing covariates are left out.
samplesheet <- droplevels(samplesheet[complete.cases(samplesheet[, covariates, drop = FALSE]), , drop = FALSE])
countmat <- countmat[, rownames(samplesheet)]
design <- model.matrix(formula, data = samplesheet)
ne <- limma::nonEstimable(design)
if (!is.null(ne)) stop(paste("Design not estimable, coefficients without information:", paste(ne, collapse = ", ")))

# Contrast between the group means over the covariate combinations (cells) in each group, every cell weighing
# equally, so unbalanced designs are averaged as balanced ones. Covariates outside design and groups do not count.
cells <- unique(samplesheet[, covariates, drop = FALSE])
cell_design <- model.matrix(formula, data = cells)
group_means <- lapply(group_specs, function(spec) colMeans(cell_design[build_mask(cells, spec), , drop = FALSE]))
contrast <- group_means[[2]] - group_means[[1]]
print(paste("Contrast set to:", paste(contrast, collapse = ", ")))
group_samples <- lapply(group_specs, function(spec) rownames(samplesheet)[build_mask(samplesheet, spec)])
relevantsamples <- unique(unlist(group_samples, use.names = FALSE))
print(paste("Relevant samples for", comparison_name, ":", paste(relevantsamples, collapse = ", ")))
write_lines(relevantsamples, relevantsamples_out)

keep <- filterByExpr(countmat, design = design, min.count = 5, min.prop = 0.49)
y <- DGEList(counts = countmat[keep, ])
y <- calcNormFactors(y, method = "TMM")
y <- estimateDisp(y, design = design)
fit <- glmQLFit(y, design = design)
res <- topTags(glmQLFTest(fit, contrast = contrast), n = Inf)$table
res$peak_id <- rownames(res)
res$group_assignment <- ifelse(res$logFC > 0, group_names[2], group_names[1])
write.table(res, file = edgeR_out, quote = FALSE, sep = '\t', row.names = FALSE)
