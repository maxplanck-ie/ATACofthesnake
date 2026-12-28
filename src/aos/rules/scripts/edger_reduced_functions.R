suppressMessages(library("edgeR"))

# Columns of design for the terms of formula that are not in reduced, terms compared as sets of variables (a:b = b:a).
dropped_coefs <- function(design, formula, reduced) {
    term_sets <- function(f) sapply(strsplit(attr(terms(f), "term.labels"), ":"), function(v) paste(sort(v), collapse = ":"))
    which(attr(design, "assign") %in% which(!term_sets(formula) %in% term_sets(reduced)))
}

# Quasi-likelihood F-test on the coefficients dropped from formula in reduced.
# countmat: peaks x samples, samplesheet: samples x covariates. Returns the edgeR table and the samples used.
edger_reduced <- function(countmat, samplesheet, formula, reduced, filter = TRUE) {
    formula <- as.formula(formula)
    reduced <- as.formula(reduced)
    # Samples with missing covariates are left out.
    samplesheet <- droplevels(samplesheet[complete.cases(samplesheet[, all.vars(formula), drop = FALSE]), , drop = FALSE])
    countmat <- countmat[, rownames(samplesheet)]
    design <- model.matrix(formula, data = samplesheet)
    ne <- limma::nonEstimable(design)
    if (!is.null(ne)) stop(paste("Design not estimable, coefficients without information:", paste(ne, collapse = ", ")))
    coefs <- dropped_coefs(design, formula, reduced)
    print(paste("Tested coefficients:", paste(colnames(design)[coefs], collapse = ", ")))

    if (filter) {
        keep <- filterByExpr(countmat, design = design, min.count = 5, min.prop = 0.49)
        countmat <- countmat[keep, ]
    }
    y <- DGEList(counts = countmat)
    y <- calcNormFactors(y, method = "TMM")
    y <- estimateDisp(y, design = design)
    fit <- glmQLFit(y, design = design)
    res <- data.frame(topTags(glmQLFTest(fit, coef = coefs), n = Inf))
    res$peak_id <- rownames(res)
    list(table = res, samples = rownames(samplesheet))
}
