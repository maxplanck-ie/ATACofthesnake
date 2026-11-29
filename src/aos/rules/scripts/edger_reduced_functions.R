suppressMessages(library("edgeR"))

get_reduced_coef <- function(full, red, ss) {
    X <- model.matrix(full, data = ss)
    full_terms <- attr(terms(full), "term.labels")
    red_terms  <- attr(terms(red), "term.labels")
    dropped_terms <- setdiff(full_terms, red_terms)
    assign_vec <- attr(X, "assign")
    dropped_idx <- match(dropped_terms, full_terms)
    coef_idx <- which(assign_vec %in% dropped_idx)
    coef_idx
}

# Quasi-likelihood F-test on the coefficients dropped from formula in reduced.
# countmat: peaks x samples, samplesheet: samples x covariates. Returns the edgeR table and the samples used.
edger_reduced <- function(countmat, samplesheet, formula, reduced, filter = TRUE) {
    formula <- as.formula(formula)
    reduced <- as.formula(reduced)
    design <- model.matrix(formula, data = samplesheet)
    reduced_coefs <- get_reduced_coef(full = formula, red = reduced, ss = samplesheet)
    print(paste("Tested coefs:", paste(reduced_coefs, collapse = ", ")))
    print(paste("Tested coef names:", paste(colnames(design)[reduced_coefs], collapse = ", ")))

    # Get relevant samples.
    mf_full <- model.frame(formula, data = samplesheet, na.action = na.pass)
    mf_red  <- model.frame(reduced, data = samplesheet, na.action = na.pass)
    ok <- complete.cases(mf_full) & complete.cases(mf_red)
    relevantsamples <- rownames(samplesheet)[ok]
    design <- design[relevantsamples, , drop = FALSE]
    countmat <- countmat[, relevantsamples]

    if (filter) {
        keep <- filterByExpr(countmat, design = design, min.count = 5, min.prop = 0.49)
        countmat <- countmat[keep, ]
    }
    y <- DGEList(counts = countmat)
    y <- estimateDisp(y, design = design)
    fit <- glmQLFit(y, design = design)
    res <- glmQLFTest(fit, coef = reduced_coefs)
    res <- data.frame(topTags(res, n = Inf))
    res$peak_id <- rownames(res)
    list(table = res, samples = relevantsamples)
}
