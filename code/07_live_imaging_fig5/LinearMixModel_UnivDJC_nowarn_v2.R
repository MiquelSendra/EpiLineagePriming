# Univariate linear mixed-effects models for longitudinal cell-tracking parameters (Fig. 5).
#
# Re-implementation of the helper LinearMixModel_UnivDJC_nowarn_v2() (D. Jiménez-Carretero)
# used for the published model table (stat_lmer_ns5.csv). For every longitudinal variable v:
#
#   scale(v) ~ effect.var * ns(time.var, k) + (1 + ns(time.var, k) || id.var)
#
# i.e. fixed effects for cell type, a natural cubic spline of time and their interaction, with
# uncorrelated random intercepts and random spline-of-time slopes per track. This specification
# reproduces the published coefficients and p values of stat_lmer_ns5.csv. The variable is z-scored
# (norm.cont.vars = TRUE) or log-transformed (log.cont.vars = TRUE) before fitting. p values are
# Satterthwaite t-tests (lmerTest); confidence intervals are Wald 95% intervals.
#
# Returns one row per coefficient involving effect.var:
#   Param, Effect, Nobs, Nsamp, Coef, CI_low, CI_upp, pval, Model
# and, if out.path is given, writes it to
#   out.path/resultsTablesLinMixMod/Results.Effect_<effect>.Time_ns(<time>,<k>).Param_Norm...csv

suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(splines)
})

LinearMixModel_UnivDJC_nowarn_v2 <- function(data, time.var, effect.var, id.var, long.vars,
                                             log.cont.vars = FALSE, norm.cont.vars = TRUE,
                                             cov.vars = NULL, cov.vars.interaction = "+",
                                             param.cov.vars.interaction = "+", rem.vars = NULL,
                                             ns.time.var = NULL, out.path = NULL) {
  data <- as.data.frame(data)
  data[[effect.var]] <- factor(data[[effect.var]])
  time_term <- if (is.null(ns.time.var)) time.var else sprintf("ns(%s, %d)", time.var, ns.time.var)
  covs <- if (length(cov.vars)) paste0(" + ", paste(cov.vars, collapse = " + ")) else ""
  long.vars <- setdiff(long.vars, rem.vars)
  ctrl <- lmerControl(calc.derivs = FALSE, check.conv.singular = "ignore")

  res <- lapply(long.vars, function(v) {
    d <- data[!is.na(data[[v]]) & is.finite(data[[v]]),
              c(v, time.var, effect.var, id.var, cov.vars)]
    if (nrow(d) < 10 || length(unique(d[[effect.var]])) < 2) return(NULL)
    y <- d[[v]]
    if (log.cont.vars) y <- log(y - min(y) + 1)
    if (norm.cont.vars) y <- as.numeric(scale(y))
    d$.y <- y
    f <- as.formula(sprintf(".y ~ %s * %s%s + (1 + %s || %s)",
                            effect.var, time_term, covs, time_term, id.var))
    fit <- tryCatch(suppressWarnings(suppressMessages(lmerTest::lmer(f, data = d, control = ctrl))),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    co <- summary(fit)$coefficients
    keep <- grepl(paste0("^", effect.var), rownames(co))
    ci <- suppressMessages(confint(fit, parm = rownames(co)[keep], method = "Wald"))
    data.frame(Param = v, Effect = rownames(co)[keep], Nobs = nrow(d),
               Nsamp = length(unique(d[[id.var]])), Coef = co[keep, "Estimate"],
               CI_low = ci[, 1], CI_upp = ci[, 2], pval = co[keep, "Pr(>|t|)"],
               Model = "lmer", row.names = NULL, check.names = FALSE)
  })
  res <- do.call(rbind, res)

  if (!is.null(out.path)) {
    od <- file.path(out.path, "resultsTablesLinMixMod")
    dir.create(od, showWarnings = FALSE, recursive = TRUE)
    nm <- sprintf("Results.Effect_%s.Time_%s.Param_%s.Cov_%s.Interact_.Subset_.csv", effect.var,
                  gsub(" ", "", time_term), if (norm.cont.vars) "Norm" else "Raw",
                  paste(cov.vars, collapse = "-"))
    write.csv(res, file.path(od, nm), row.names = FALSE)
  }
  res
}
