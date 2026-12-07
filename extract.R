semtext <- function(fit, x2=T, cfi=F, tli=T, rmsea=T, rmsea.ci=T, srmr=T, bic=F, aic=F,
                    clipboard=T, type = "robust", srmr.type = "srmr", output="text",
                    modelnames=NULL, rmsea.ci.level = 0.90,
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
      message(model.names[i], ": no scaled test statistic available (estimator = ",
              lavaan::lavInspect(fits[[i]], "options")$estimator,
              "); standard fit statistics are reported.")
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
      if (cfi) parts <- c(parts, paste0("CFI = ", fmt(v[["cfi"]], 3)))
      if (tli) parts <- c(parts, paste0("TLI = ", fmt(v[["tli"]], 3)))
      if (rmsea) {
        r <- paste0("RMSEA = ", fmt(v[["rmsea"]], 3))
        if (rmsea.ci) {
          r <- paste0(r, " with ", round(100 * v[["rmsea.ci.level"]]), "% CI = [",
                      fmt(v[["rmsea.ci.lower"]], 3), ", ", fmt(v[["rmsea.ci.upper"]], 3), "]")
        }
        parts <- c(parts, r)
      }
      if (srmr) parts <- c(parts, paste0("SRMR = ", fmt(v[["srmr"]], 3)))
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
    if (cfi) cols$CFI <- round(V[, "cfi"], 3)
    if (tli) cols$TLI <- round(V[, "tli"], 3)
    if (rmsea) {
      cols$RMSEA <- round(V[, "rmsea"], 3)
      if (rmsea.ci) {
        cols$lower <- round(V[, "rmsea.ci.lower"], 3)
        cols$upper <- round(V[, "rmsea.ci.upper"], 3)
      }
    }
    if (srmr) cols$SRMR <- round(V[, "srmr"], 3)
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
