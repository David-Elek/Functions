semtext <- function(fit, x2=T, cfi=F, tli=T, rmsea=T, rmsea.ci=T, srmr=T, bic=F, aic=F,
                    clipboard=T, type = "robust", srmr.type = "srmr", output="text",
                    modelnames=NULL, rmsea.ci.level = 0.90,
                    nested = F, nested.method = "default", rmsea.d = T, afi.diff = F,
                    sep = "\t", dec=",") {
  ## fit: a fitted lavaan model, or a (optionally named) list of fitted lavaan models
  ## type: "robust" (default), "scaled" or "standard"
  ##   - "robust": chi2 = scaled test statistic; CFI, TLI and RMSEA (incl. CI) = the
  ##     robust versions (Brosseau-Liard & Savalei, 2012, 2014; Savalei, 2018, 2021;
  ##     Zhang & Savalei, 2023). The lavaan documentation recommends these over the
  ##     ".scaled" versions whenever they are available. If lavaan returns NA for a
  ##     robust index (e.g., ordered data with a non-positive-definite polychoric
  ##     matrix, or constrained thresholds), the ".scaled" value is used instead
  ##     and a warning is issued.
  ##   - "scaled": the older "naive" scaled indices (scaled chi2 plugged into the
  ##     standard formulas); kept for backward compatibility.
  ##   - "standard": the uncorrected statistics.
  ##   For models fitted without a scaled test (e.g., estimator = "ML"),
  ##   "robust"/"scaled" fall back to the standard statistics with a message.
  ## srmr.type: srmr, srmr_bentler, srmr_bentler_nomean, srmr_bollen, srmr_bollen_nomean,
  ##   srmr_mplus, srmr_mplus_nomean, crmr, crmr_nomean
  ##   (note: srmr_mplus is NA for models with ordered indicators)
  ## rmsea.ci.level: level of the RMSEA confidence interval (default 0.90)
  ## nested: if TRUE (and fit is a list of 2+ models), each model is compared with
  ##   the PREVIOUS model in the list (e.g., configural -> metric -> scalar) using
  ##   lavaan::lavTestLRT(). Reported: chi2 difference test (dx2, ddf, p) and, if
  ##   rmsea.d = TRUE, RMSEA_D with CI (Savalei, Brace, & Fouladi, 2023).
  ##   - With type = "robust"/"scaled" and robust estimators, the scaled difference
  ##     test is used (method chosen by nested.method; lavaan's "default" is
  ##     Satorra-Bentler 2001 for MLM/MLR, Satorra 2000 for WLSMV). RMSEA_D uses
  ##     the Satorra-Bentler (2001) scaling factor, as lavTestLRT() itself does.
  ##   - With type = "standard", the unscaled (standard) difference test is used.
  ##   - RMSEA_D is NA for models with missing = "ml"/FIML (lavaan does not
  ##     provide it there) or when the scaling factor cannot be computed (e.g.,
  ##     ordered data with a scaled-shifted test).
  ## nested.method: passed to lavTestLRT(method = ...): "default",
  ##   "satorra.bentler.2001", "satorra.bentler.2010", "satorra.2000", "standard"
  ## rmsea.d: report RMSEA_D (with CI at rmsea.ci.level) when nested = TRUE
  ## afi.diff: if TRUE (and fit is a list of 2+ models), report the change in each
  ##   requested fit index (CFI, TLI, RMSEA, SRMR) relative to the PREVIOUS model in
  ##   the list, computed as model i - model i-1 (e.g., dCFI = CFI_metric -
  ##   CFI_configural; a drop in CFI is negative, a rise in RMSEA positive), from
  ##   unrounded values. Independent of 'nested' (can be used with or without it).
  ## output: "text" or "table"
  ## modelnames: optional character vector of model names (otherwise taken from
  ##   names(fit), or from the call)

  type <- match.arg(type, c("robust", "scaled", "standard"))
  output <- match.arg(output, c("text", "table"))

  ## single model or list of models
  single <- inherits(fit, "lavaan")
  if (single) {
    fits <- list(fit)
  } else if (is.list(fit) && length(fit) > 0 &&
             all(vapply(fit, inherits, logical(1), what = "lavaan"))) {
    fits <- fit
  } else {
    stop("'fit' must be a fitted lavaan model or a list of fitted lavaan models.")
  }
  models <- length(fits)
  if (nested && models < 2) stop("nested = TRUE needs a list of at least two models.")
  if (afi.diff && models < 2) stop("afi.diff = TRUE needs a list of at least two models.")

  ## model names
  if (!is.null(modelnames)) {
    model.names <- as.character(modelnames)
  } else if (!single && !is.null(names(fits)) && all(names(fits) != "")) {
    model.names <- names(fits)
  } else {
    arg <- substitute(fit)
    if (single) {
      model.names <- paste(deparse(arg), collapse = "")
    } else if (is.call(arg) && identical(arg[[1]], as.name("list"))) {
      model.names <- vapply(as.list(arg)[-1], function(a) paste(deparse(a), collapse = ""),
                            character(1))
    } else {
      model.names <- paste0("Model ", seq_len(models))
    }
  }
  if (length(model.names) != models) {
    stop("Length of 'modelnames' does not match the number of models.")
  }

  ## extract fit measures
  ## (lavaan >= 0.7 takes options inside 'fit_measures'; 0.6-x uses 'fm.args')
  get.fm <- function(f) {
    if (utils::packageVersion("lavaan") >= "0.7") {
      lavaan::fitMeasures(f, fit_measures = list(fit_measures = "all",
                                                 rmsea_ci_level = rmsea.ci.level))
    } else {
      lavaan::fitMeasures(f, fm.args = list(rmsea.ci.level = rmsea.ci.level))
    }
  }
  fitvalue <- lapply(fits, get.fm)

  ## safe lookup (NA if the measure does not exist)
  getv <- function(fm, name) {
    if (name %in% names(fm)) unname(fm[[name]]) else NA_real_
  }

  ## which names to use for model i
  pick <- function(fm, i) {
    has.scaled <- !is.na(getv(fm, "chisq.scaled"))
    t <- type
    if (t != "standard" && !has.scaled) {
      no.scaled <<- c(no.scaled, model.names[i])
      t <- "standard"
    }
    sfx <- switch(t, standard = "", scaled = ".scaled", robust = ".robust")
    x2.n <- if (t == "standard") c("chisq", "df", "pvalue") else
      c("chisq.scaled", "df.scaled", "pvalue.scaled")
    idx <- c(cfi = paste0("cfi", sfx), tli = paste0("tli", sfx),
             rmsea = paste0("rmsea", sfx),
             rmsea.ci.lower = paste0("rmsea.ci.lower", sfx),
             rmsea.ci.upper = paste0("rmsea.ci.upper", sfx))
    if (t == "robust") {
      used <- c(cfi = cfi, tli = tli, rmsea = rmsea,
                rmsea.ci.lower = rmsea && rmsea.ci, rmsea.ci.upper = rmsea && rmsea.ci)
      na.k <- names(idx)[used & vapply(idx, function(n) is.na(getv(fm, n)), logical(1))]
      if (length(na.k) > 0) {
        idx[na.k] <- sub("\\.robust$", ".scaled", idx[na.k])
        warning(model.names[i], ": robust ", paste(toupper(unique(sub("\\..*", "", na.k))),
                                                   collapse = "/"),
                " not available (NA) for this model; the scaled version is reported instead.",
                call. = FALSE)
      }
    }
    list(x2 = x2.n, idx = idx, type = t)
  }

  no.scaled <- character(0)
  vals <- lapply(seq_len(models), function(i) {
    fm <- fitvalue[[i]]
    p <- pick(fm, i)
    srmr.n <- if (is.null(srmr.type)) "srmr" else srmr.type
    c(chisq = getv(fm, p$x2[1]), df = getv(fm, p$x2[2]), pvalue = getv(fm, p$x2[3]),
      cfi = getv(fm, p$idx[["cfi"]]), tli = getv(fm, p$idx[["tli"]]),
      rmsea = getv(fm, p$idx[["rmsea"]]),
      rmsea.ci.lower = getv(fm, p$idx[["rmsea.ci.lower"]]),
      rmsea.ci.upper = getv(fm, p$idx[["rmsea.ci.upper"]]),
      srmr = getv(fm, srmr.n), bic = getv(fm, "bic"), aic = getv(fm, "aic"),
      rmsea.ci.level = getv(fm, "rmsea.ci.level"))
  })
  if (length(no.scaled) > 0) {
    message("No scaled test statistic available (e.g., estimator = \"ML\"); standard fit ",
            "statistics are reported for: ", paste(no.scaled, collapse = ", "))
  }

  ## change in fit indices relative to the previous model (model i - model i-1)
  afi.d <- NULL
  if (afi.diff) {
    A <- do.call(rbind, vals)[, c("cfi", "tli", "rmsea", "srmr"), drop = FALSE]
    afi.d <- rbind(NA, A[-1, , drop = FALSE] - A[-models, , drop = FALSE])
    rownames(afi.d) <- NULL
  }

  ## nested model comparisons (model i vs. model i-1)
  rmsea.d.ci <- function(x2, df, n, g, c.hat, level) {
    ## CI for RMSEA_D, same algorithm as lavaan's RMSEA CI (x2 = scaled difference)
    if (!is.finite(x2) || !is.finite(df) || df < 1 || !is.finite(c.hat)) return(c(NA, NA))
    lo.p <- (1 - level) / 2; up.p <- 1 - lo.p
    f.low <- function(l) pchisq(x2, df, ncp = l) - up.p
    f.up <- function(l) pchisq(x2, df, ncp = l) - lo.p
    lam.l <- if (f.low(0) < 0) 0 else
      tryCatch(uniroot(f.low, c(0, x2))$root, error = function(e) NA)
    n.max <- max(n, x2 * 4)
    lam.u <- if (f.up(n.max) > 0 || f.up(0) < 0) 0 else
      tryCatch(uniroot(f.up, c(0, n.max))$root, error = function(e) NA)
    sqrt(c.hat * c(lam.l, lam.u) / (n * df)) * sqrt(g)
  }

  nest <- NULL
  if (nested) {
    lrt.method <- if (type == "standard") "standard" else nested.method
    nest <- lapply(seq_len(models), function(i) {
      out <- c(dchisq = NA, ddf = NA, dpvalue = NA,
               rmsea.d = NA, rmsea.d.ci.lower = NA, rmsea.d.ci.upper = NA)
      if (i == 1) return(out)
      m0 <- fits[[i - 1]]; m1 <- fits[[i]]
      res <- lavaan::lavTestLRT(m0, m1, method = lrt.method)
      out[c("dchisq", "ddf", "dpvalue")] <-
        unlist(res[2, c("Chisq diff", "Df diff", "Pr(>Chisq)")])
      if (rmsea.d) {
        opts <- lavaan::lavInspect(m1, "options")
        if (opts$missing != "listwise") {
          message(model.names[i], ": RMSEA_D not available for missing = '", opts$missing, "'.")
          return(out)
        }
        n <- lavaan::lavInspect(m1, "ntotal"); g <- lavaan::lavInspect(m1, "ngroups")
        ## unscaled (standard) chi2 difference
        d.std <- abs(res[2, "Chisq"] - res[1, "Chisq"]); d.df <- abs(res[2, "Df"] - res[1, "Df"])
        c.hat <- 1
        scaled.fit <- !is.na(getv(fitvalue[[i]], "chisq.scaled"))
        if (type != "standard" && scaled.fit) {
          ## Satorra-Bentler (2001) scaling factor of the difference test
          sb <- tryCatch(suppressWarnings(
            lavaan::lavTestLRT(m0, m1, method = "satorra.bentler.2001")),
            error = function(e) NULL)
          ## (lavaan falls back to an unscaled test, scaled = FALSE, if it fails)
          sb.ok <- !is.null(sb) && !identical(attr(sb, "scaled"), FALSE)
          sb.d <- if (sb.ok) sb[2, "Chisq diff"] else NA
          c.hat <- if (is.finite(sb.d) && sb.d > 0) d.std / sb.d else NA
          if (!is.finite(c.hat) || c.hat <= 0) {
            message(model.names[i], ": robust RMSEA_D could not be computed ",
                    "(no valid Satorra-Bentler scaling factor).")
            return(out)
          }
        }
        out[["rmsea.d"]] <- if (d.df > 0)
          sqrt(max(0, (d.std / n) / d.df - c.hat / n)) * sqrt(g) else NA
        out[c("rmsea.d.ci.lower", "rmsea.d.ci.upper")] <-
          rmsea.d.ci(d.std / c.hat, d.df, n, g, c.hat, rmsea.ci.level)
      }
      out
    })
  }

  ## copy to clipboard (Windows, macOS; X11 needs xclip)
  to.clipboard <- function(writer) {
    con <- NULL
    ok <- tryCatch({
      sys <- Sys.info()[["sysname"]]
      con <- if (sys == "Windows") "clipboard" else if (sys == "Darwin") pipe("pbcopy", "w") else
        pipe("xclip -selection clipboard", "w")
      writer(con)
      TRUE
    }, error = function(e) {
      warning("Could not copy to clipboard: ", conditionMessage(e), call. = FALSE)
      FALSE
    }, finally = if (inherits(con, "connection")) close(con))
    ok
  }

  fmt <- function(x, d) formatC(x, format = "f", digits = d)

  if (output == "text") {
    lines <- vapply(seq_len(models), function(i) {
      v <- vals[[i]]
      parts <- character(0)
      if (x2) {
        p.txt <- if (is.na(v[["pvalue"]])) "= NA" else if (v[["pvalue"]] < .001) "< 0.001" else
          paste0("= ", fmt(v[["pvalue"]], 3))
        parts <- c(parts, paste0("x2(", v[["df"]], ") = ", fmt(v[["chisq"]], 1), ", p ", p.txt))
      }
      if (bic) parts <- c(parts, paste0("BIC = ", fmt(v[["bic"]], 1)))
      if (aic) parts <- c(parts, paste0("AIC = ", fmt(v[["aic"]], 1)))
      ## " (dCFI = -0.012)" etc. for models after the first
      dtxt <- function(k, lab) {
        if (!afi.diff || i == 1) return("")
        x <- afi.d[i, k]
        paste0(" (d", lab, " = ", if (!is.na(x) && x > 0) "+" else "", fmt(x, 3), ")")
      }
      if (cfi) parts <- c(parts, paste0("CFI = ", fmt(v[["cfi"]], 3), dtxt("cfi", "CFI")))
      if (tli) parts <- c(parts, paste0("TLI = ", fmt(v[["tli"]], 3), dtxt("tli", "TLI")))
      if (rmsea) {
        r <- paste0("RMSEA = ", fmt(v[["rmsea"]], 3))
        if (rmsea.ci) {
          r <- paste0(r, " with ", round(100 * v[["rmsea.ci.level"]]), "% CI = [",
                      fmt(v[["rmsea.ci.lower"]], 3), ", ", fmt(v[["rmsea.ci.upper"]], 3), "]")
        }
        parts <- c(parts, paste0(r, dtxt("rmsea", "RMSEA")))
      }
      if (srmr) parts <- c(parts, paste0("SRMR = ", fmt(v[["srmr"]], 3), dtxt("srmr", "SRMR")))
      if (nested && i > 1) {
        d <- nest[[i]]
        p.txt <- if (is.na(d[["dpvalue"]])) "= NA" else if (d[["dpvalue"]] < .001) "< 0.001" else
          paste0("= ", fmt(d[["dpvalue"]], 3))
        parts <- c(parts, paste0("dx2(", d[["ddf"]], ") = ", fmt(d[["dchisq"]], 1), ", p ", p.txt))
        if (rmsea.d) {
          parts <- c(parts, paste0("RMSEA_D = ", fmt(d[["rmsea.d"]], 3), " with ",
                                   round(100 * rmsea.ci.level), "% CI = [",
                                   fmt(d[["rmsea.d.ci.lower"]], 3), ", ",
                                   fmt(d[["rmsea.d.ci.upper"]], 3), "]"))
        }
      }
      paste(parts, collapse = ", ")
    }, character(1))
    result <- paste(lines, collapse = "\n")

    if (clipboard) {
      if (to.clipboard(function(con) cat(result, file = con))) {
        cat("Text output copied to clipboard: \n\n")
      }
    }
    cat(result, "\n")
    return(invisible(result))

  } else {
    V <- do.call(rbind, vals)
    cols <- list()
    if (x2) {
      cols$x2 <- round(V[, "chisq"], 1)
      cols$df <- V[, "df"]
      cols$p <- round(V[, "pvalue"], 3)
    }
    if (bic) cols$BIC <- round(V[, "bic"], 1)
    if (aic) cols$AIC <- round(V[, "aic"], 1)
    if (cfi) {
      cols$CFI <- round(V[, "cfi"], 3)
      if (afi.diff) cols$dCFI <- round(afi.d[, "cfi"], 3)
    }
    if (tli) {
      cols$TLI <- round(V[, "tli"], 3)
      if (afi.diff) cols$dTLI <- round(afi.d[, "tli"], 3)
    }
    if (rmsea) {
      cols$RMSEA <- round(V[, "rmsea"], 3)
      if (rmsea.ci) {
        cols$lower <- round(V[, "rmsea.ci.lower"], 3)
        cols$upper <- round(V[, "rmsea.ci.upper"], 3)
      }
      if (afi.diff) cols$dRMSEA <- round(afi.d[, "rmsea"], 3)
    }
    if (srmr) {
      cols$SRMR <- round(V[, "srmr"], 3)
      if (afi.diff) cols$dSRMR <- round(afi.d[, "srmr"], 3)
    }
    if (nested) {
      N <- do.call(rbind, nest)
      cols$dx2 <- round(N[, "dchisq"], 1)
      cols$ddf <- N[, "ddf"]
      cols$dp <- round(N[, "dpvalue"], 3)
      if (rmsea.d) {
        cols$RMSEA_D <- round(N[, "rmsea.d"], 3)
        cols$D.lower <- round(N[, "rmsea.d.ci.lower"], 3)
        cols$D.upper <- round(N[, "rmsea.d.ci.upper"], 3)
      }
    }
    if (length(cols) == 0) stop("No fit measures selected.")
    result <- do.call(cbind, cols)
    rownames(result) <- model.names

    if (clipboard) {
      if (to.clipboard(function(con) write.table(result, con, sep = sep, dec = dec,
                                                 col.names = NA, quote = TRUE))) {
        cat("Output copied to clipboard: \n\n")
      }
    }
    return(result)
  }
}
