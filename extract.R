semtext <- function(fit, x2=T, cfi=F, tli=T, rmsea=T, rmsea.ci=T, srmr=T, bic=F, aic=F,
                    clipboard=T, type = "robust", srmr.type = "srmr", output="text",
                    modelnames=NULL, rmsea.ci.level = 0.90,
                    nested = F, nested.method = "default", nested.test = "default",
                    nested.args = list(), rmsea.d = T, afi.diff = F,
                    perm = F, nPermute = 1000, parallelType = NULL, ncpus = NULL,
                    iseed = 12345, perm.file = NULL, perm.rerun = F, perm.args = list(),
                    sep = "\t", dec=",") {
  ## fit: a fitted lavaan model, or a (optionally named) list of fitted lavaan models
  ## type: "robust" (default), "scaled" or "standard"
  ##   - "robust": chi2 = scaled test statistic; CFI, TLI and RMSEA (incl. CI) = the
  ##     robust versions (Brosseau-Liard & Savalei, 2012, 2014; Savalei, 2018, 2021;
  ##     Zhang & Savalei, 2023). The lavaan documentation recommends these over the
  ##     ".scaled" versions whenever they are available. If lavaan returns NA for a
  ##     robust index in ANY of the models (e.g., ordered data with a non-positive-
  ##     definite polychoric matrix, or thresholds constrained across groups), the
  ##     ".scaled" versions are reported for ALL models (so that values and their
  ##     differences stay comparable), with one note.
  ##   - "scaled": the older "naive" scaled indices (scaled chi2 plugged into the
  ##     standard formulas); kept for backward compatibility.
  ##   - "standard": the uncorrected statistics.
  ##   For models fitted without a scaled test (e.g., estimator = "ML"),
  ##   "robust"/"scaled" fall back to the standard statistics with a note.
  ## srmr.type: srmr, srmr_bentler, srmr_bentler_nomean, srmr_bollen, srmr_bollen_nomean,
  ##   srmr_mplus, srmr_mplus_nomean, crmr, crmr_nomean
  ##   (note: srmr_mplus is NA for models with ordered indicators)
  ## rmsea.ci.level: level of the RMSEA confidence interval (default 0.90)
  ## nested: if TRUE (and fit is a list of 2+ models), each model is compared with
  ##   the PREVIOUS model in the list (e.g., configural -> metric -> scalar) using
  ##   lavaan::lavTestLRT(). Reported: chi2 difference test (dx2, ddf, p) and, if
  ##   rmsea.d = TRUE, RMSEA_D with CI (Savalei, Brace, & Fouladi, 2023). The test
  ##   that was run is reported in one line (a message) above the output; warnings
  ##   from lavTestLRT() are collected and reported once each.
  ##   - With type = "robust"/"scaled" and robust estimators, the scaled difference
  ##     test is used (lavaan's "default" method is Satorra-Bentler 2001 for MLM/MLR,
  ##     Satorra 2000 for WLSMV). RMSEA_D uses the Satorra-Bentler (2001) scaling
  ##     factor, as lavTestLRT() itself does.
  ##   - With type = "standard", the unscaled (standard) difference test is used.
  ##   - RMSEA_D is NA for models with missing = "ml"/FIML (lavaan does not
  ##     provide it there) and for models without a Satorra-Bentler-type scaled
  ##     test (e.g., WLSMV, which uses a scaled-and-shifted test).
  ## nested.method: lavTestLRT(method = ...): "default", "satorra.bentler.2001",
  ##   "satorra.bentler.2010", "satorra.2000", "standard"
  ## nested.test: lavTestLRT(test = ...): which scaled test statistic to use if the
  ##   models were fitted with several (e.g., "satorra.bentler", "yuan.bentler",
  ##   "yuan.bentler.mplus"); "default" = the first scaled test of the model.
  ## nested.args: list of further arguments for lavTestLRT(), e.g.
  ##   list(scaled_shifted = FALSE) (lavaan >= 0.7) / list(scaled.shifted = FALSE) (0.6-x)
  ## rmsea.d: report RMSEA_D (with CI at rmsea.ci.level) when nested = TRUE
  ## afi.diff: if TRUE (and fit is a list of 2+ models), report the change in each
  ##   requested fit index (CFI, TLI, RMSEA, SRMR) relative to the PREVIOUS model in
  ##   the list, computed as model i - model i-1 (e.g., dCFI = CFI_metric -
  ##   CFI_configural; a drop in CFI is negative, a rise in RMSEA positive), from
  ##   unrounded values. Independent of 'nested' (can be used with or without it).
  ## perm: if TRUE (requires nested = TRUE and the semTools package), each pair of
  ##   consecutive models is also tested with semTools::permuteMeasEq() (permutation
  ##   of group membership; Jorgensen et al., 2018). Permutation p-values are
  ##   reported for the chi2 difference and for the change in each requested index
  ##   (same index versions as in the output; afi.diff is switched on). Only for
  ##   multiple-group models fitted to raw data.
  ## nPermute: number of permutations (default 1000)
  ## parallelType: "none", "multicore" or "snow"; NULL (default) = "snow" on
  ##   Windows, "multicore" elsewhere (or "none" if only one core is available)
  ## ncpus: number of cores; NULL (default) = all detected cores minus one
  ## iseed: seed for reproducible permutations (default 12345)
  ## perm.file: optional path to an .rds file. If the file exists, the saved
  ##   permutation results are loaded (and checked against the current models)
  ##   instead of being recomputed; otherwise the new results are saved there.
  ##   The file holds the full permuteMeasEq objects (see readRDS(perm.file)$results).
  ## perm.rerun: if TRUE, recompute the permutations and overwrite perm.file
  ## perm.args: list of further arguments for permuteMeasEq(), e.g.
  ##   list(maxSparse = 10, maxNonconv = 10)
  ## output: "text" or "table"
  ## modelnames: optional character vector of model names (otherwise taken from
  ##   names(fit), or from the call)

  type <- match.arg(type, c("robust", "scaled", "standard"))
  caller.env <- parent.frame()  # where the models' calls can be evaluated (perm = TRUE)
  output <- match.arg(output, c("text", "table"))

  ## notes are collected and printed once, as one message block, before the output
  notes <- character(0)
  note <- function(...) notes <<- c(notes, paste0(...))
  squish <- function(x) gsub("\\s+", " ", trimws(sub("^lavaan->[^:]*:\\s*", "", x)))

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
  if (perm) {
    if (!nested) stop("perm = TRUE requires nested = TRUE.")
    if (!requireNamespace("semTools", quietly = TRUE)) {
      stop("perm = TRUE requires the semTools package: install.packages(\"semTools\")")
    }
    afi.diff <- TRUE
  }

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
  pair.names <- if (models > 1)
    paste(model.names[-1], "vs", model.names[-models]) else character(0)

  ## report each distinct warning once, with the models/comparisons it concerns
  warn.once <- function(w, where, prefix) {
    ## w: list of character vectors (one per model/comparison)
    msgs <- unique(unlist(w))
    for (m in msgs) {
      hit <- where[vapply(w, function(x) m %in% x, logical(1))]
      warning(prefix, " [", paste(hit, collapse = "; "), "]: ", squish(m), call. = FALSE)
    }
  }

  ## extract fit measures
  ## (lavaan >= 0.7 takes options inside 'fit_measures'; 0.6-x uses 'fm.args')
  get.fm <- function(f) {
    if (utils::packageVersion("lavaan") >= "0.7") {
      lavaan::fitMeasures(f, fit_measures = list(fit_measures = "all",
                                                 rmsea_ci_level = rmsea.ci.level,
                                                 robust = type == "robust"))
    } else {
      lavaan::fitMeasures(f, fm.args = list(rmsea.ci.level = rmsea.ci.level,
                                            robust = type == "robust"))
    }
  }
  fm.warn <- vector("list", models)
  fitvalue <- lapply(seq_len(models), function(i) {
    withCallingHandlers(get.fm(fits[[i]]), warning = function(w) {
      fm.warn[[i]] <<- c(fm.warn[[i]], conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  })

  ## safe lookup (NA if the measure does not exist)
  getv <- function(fm, name) {
    if (name %in% names(fm)) unname(fm[[name]]) else NA_real_
  }

  ## which type of statistics each model uses
  has.scaled <- vapply(fitvalue, function(fm) !is.na(getv(fm, "chisq.scaled")), logical(1))
  mtype <- rep(type, models)
  if (type != "standard" && any(!has.scaled)) {
    mtype[!has.scaled] <- "standard"
    note("No scaled test statistic (e.g., estimator = \"ML\"): standard fit statistics ",
         "are reported for: ", paste(model.names[!has.scaled], collapse = ", "), ".")
  }
  rob.warn <- rep(FALSE, models)
  if (type == "robust") {
    req <- c(if (cfi) "cfi", if (tli) "tli", if (rmsea) "rmsea",
             if (rmsea && rmsea.ci) c("rmsea.ci.lower", "rmsea.ci.upper"))
    rob.na <- vapply(seq_len(models), function(i) {
      mtype[i] == "robust" && length(req) > 0 &&
        any(is.na(vapply(paste0(req, ".robust"), getv, numeric(1), fm = fitvalue[[i]])))
    }, logical(1))
    if (any(rob.na)) {
      mtype[mtype == "robust"] <- "scaled"
      ## lavaan's own warning(s) about the missing robust indices are replaced by this note
      rob.warn <- vapply(fm.warn, function(w) any(grepl("robust", w)), logical(1))
      why <- unlist(fm.warn[rob.na])
      reason <- if (any(grepl("threshold", why))) "thresholds constrained across groups" else
        if (any(grepl("positive", why))) "polychoric/tetrachoric matrix not positive definite" else
          "lavaan returned NA"
      labs <- toupper(sub("\\..*", "", unique(req)))
      labs <- paste(unique(labs), collapse = "/")
      note("Robust ", labs, " not available for: ",
           paste(model.names[rob.na], collapse = ", "), " (", reason, "). ",
           "SCALED ", labs, " are reported for ALL models",
           if (any(!rob.na & has.scaled)) paste0(" (incl. ", paste(model.names[!rob.na & has.scaled],
                                                                     collapse = ", "), ")"),
           " so that they stay comparable.")
    }
  }
  ## other fitMeasures() warnings: once each
  other.warn <- lapply(seq_len(models), function(i) {
    if (rob.warn[i] || type != "robust") grep("robust", fm.warn[[i]], value = TRUE, invert = TRUE) else fm.warn[[i]]
  })
  warn.once(other.warn, model.names, "fitMeasures()")

  ## fit-measure names used for model i
  fm.names <- function(i) {
    t <- mtype[i]
    sfx <- switch(t, standard = "", scaled = ".scaled", robust = ".robust")
    x2.n <- if (t == "standard") c("chisq", "df", "pvalue") else
      c("chisq.scaled", "df.scaled", "pvalue.scaled")
    c(chisq = x2.n[1], df = x2.n[2], pvalue = x2.n[3],
      cfi = paste0("cfi", sfx), tli = paste0("tli", sfx), rmsea = paste0("rmsea", sfx),
      rmsea.ci.lower = paste0("rmsea.ci.lower", sfx),
      rmsea.ci.upper = paste0("rmsea.ci.upper", sfx),
      srmr = if (is.null(srmr.type)) "srmr" else srmr.type)
  }

  vals <- lapply(seq_len(models), function(i) {
    fm <- fitvalue[[i]]
    n <- fm.names(i)
    c(vapply(n, getv, numeric(1), fm = fm),
      bic = getv(fm, "bic"), aic = getv(fm, "aic"),
      rmsea.ci.level = getv(fm, "rmsea.ci.level"))
  })

  ## change in fit indices relative to the previous model (model i - model i-1)
  afi.d <- NULL
  if (afi.diff) {
    A <- do.call(rbind, vals)[, c("cfi", "tli", "rmsea", "srmr"), drop = FALSE]
    afi.d <- rbind(NA, A[-1, , drop = FALSE] - A[-models, , drop = FALSE])
    rownames(afi.d) <- NULL
    if (length(unique(mtype)) > 1) {
      note("Index differences mix standard and ", setdiff(unique(mtype), "standard")[1],
           " values (models with and without a scaled test).")
    }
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
    lrt.warn <- vector("list", models - 1)
    lrt.desc <- character(models - 1)
    d.na <- character(models - 1)  # reason why RMSEA_D is NA, per comparison
    nest <- lapply(seq_len(models), function(i) {
      out <- c(dchisq = NA, ddf = NA, dpvalue = NA,
               rmsea.d = NA, rmsea.d.ci.lower = NA, rmsea.d.ci.upper = NA)
      if (i == 1) return(out)
      m0 <- fits[[i - 1]]; m1 <- fits[[i]]
      mn <- model.names[c(i - 1, i)]
      lrt <- if (utils::packageVersion("lavaan") >= "0.7") {
        function(...) lavaan::lavTestLRT(m0, m1, ..., model_names = mn)
      } else {
        function(...) lavaan::lavTestLRT(m0, m1, ..., model.names = mn)
      }
      res <- tryCatch(withCallingHandlers(
        do.call(lrt, c(list(method = lrt.method, test = nested.test), nested.args)),
        warning = function(w) {
          lrt.warn[[i - 1]] <<- c(lrt.warn[[i - 1]], conditionMessage(w))
          invokeRestart("muffleWarning")
        }), error = function(e) {
          stop("lavTestLRT() failed for ", pair.names[i - 1], ": ", squish(conditionMessage(e)),
               call. = FALSE)
        })
      ## which test was run (first line of lavaan's heading + scaled test used)
      head <- strsplit(attr(res, "heading"), "\n")[[1]]
      head <- trimws(head[nzchar(trimws(head))][1])
      tst <- attr(res, "test")
      if (is.null(tst)) {
        tst <- setdiff(lavaan::lavInspect(m1, "options")$test, "standard")
        if (nested.test != "default") tst <- nested.test
        tst <- if (length(tst) > 0 && !grepl("^Chi-Squared", head)) tst[1] else "standard"
      }
      lrt.desc[i - 1] <<- paste0(head, if (tst != "standard") paste0(", test = \"", tst, "\""))
      out[c("dchisq", "ddf", "dpvalue")] <-
        unlist(res[2, c("Chisq diff", "Df diff", "Pr(>Chisq)")])
      if (rmsea.d) {
        opts <- lavaan::lavInspect(m1, "options")
        if (opts$missing != "listwise") {
          d.na[i - 1] <<- paste0("missing = \"", opts$missing,
                                 "\"; lavaan does not provide RMSEA_D there")
          return(out)
        }
        n <- lavaan::lavInspect(m1, "ntotal"); g <- lavaan::lavInspect(m1, "ngroups")
        ## unscaled (standard) chi2 difference
        d.std <- abs(res[2, "Chisq"] - res[1, "Chisq"]); d.df <- abs(res[2, "Df"] - res[1, "Df"])
        c.hat <- 1
        if (type != "standard" && has.scaled[i]) {
          ## Satorra-Bentler (2001) scaling factor of the difference test
          sb <- tryCatch(suppressWarnings(
            do.call(lrt, list(method = "satorra.bentler.2001", test = nested.test))),
            error = function(e) e)
          ## (lavaan falls back to an unscaled test, scaled = FALSE, if it fails)
          sb.ok <- !inherits(sb, "error") && !identical(attr(sb, "scaled"), FALSE)
          sb.d <- if (sb.ok) sb[2, "Chisq diff"] else NA
          c.hat <- if (is.finite(sb.d) && sb.d > 0) d.std / sb.d else NA
          if (!is.finite(c.hat) || c.hat <= 0) {
            ts <- setdiff(opts$test, "standard")
            d.na[i - 1] <<- if (inherits(sb, "error"))
              paste0("robust RMSEA_D needs a Satorra-Bentler-type scaled test (MLM/MLR); ",
                     "the models use test = \"", ts[1], "\"") else
              "no valid Satorra-Bentler scaling factor for the difference test"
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
    ## one line describing the difference test(s)
    if (length(unique(lrt.desc)) == 1) {
      note("Chi-square difference test (lavTestLRT): ", lrt.desc[1], ".")
    } else {
      note("Chi-square difference tests (lavTestLRT): ",
           paste0(pair.names, ": ", lrt.desc, collapse = "; "), ".")
    }
    ## RMSEA_D not available: one note per reason; if it is not available for any
    ## comparison, its columns/text are left out of the output altogether
    show.d <- rmsea.d && any(d.na == "")
    for (r in setdiff(unique(d.na), "")) {
      note("RMSEA_D not available for ", paste(pair.names[d.na == r], collapse = ", "),
           " (", r, ")", if (rmsea.d && !show.d) "; RMSEA_D is omitted from the output", ".")
    }
    warn.once(lrt.warn, pair.names, "lavTestLRT()")
  }

  ## permutation tests (semTools::permuteMeasEq), model i (con) vs. model i-1 (uncon)
  pp <- NULL
  if (perm) {
    keys <- c("chisq", if (cfi) "cfi", if (tli) "tli", if (rmsea) "rmsea", if (srmr) "srmr")
    afis <- lapply(2:models, function(i) {
      n <- fm.names(i)
      ## chi2: standard statistic (its permutation distribution is the test)
      stats::setNames(c("chisq", n[setdiff(keys, "chisq")]), keys)
    })
    obs <- lapply(2:models, function(i) {
      vapply(afis[[i - 1]], function(a) getv(fitvalue[[i]], a) - getv(fitvalue[[i - 1]], a),
             numeric(1))
    })
    ## load saved results?
    perm.res <- NULL
    if (!is.null(perm.file) && file.exists(perm.file) && !perm.rerun) {
      saved <- readRDS(perm.file)
      ok <- is.list(saved) && length(saved$results) == models - 1
      if (ok) {
        for (k in seq_len(models - 1)) {
          p <- saved$results[[k]]
          a <- unname(afis[[k]])
          ok <- ok && methods::is(p, "permuteMeasEq") && all(a %in% names(p@AFI.obs)) &&
            isTRUE(all.equal(unname(p@AFI.obs[a]), unname(obs[[k]]), tolerance = 1e-6))
        }
      }
      if (!ok) {
        stop("The permutation results in '", perm.file, "' do not match the current models ",
             "or fit indices (e.g., other models, other 'type', or other indices requested). ",
             "Use another perm.file, or perm.rerun = TRUE to recompute and overwrite it.",
             call. = FALSE)
      }
      perm.res <- saved$results
      note("Permutation results loaded from '", perm.file, "' (saved ",
           format(saved$created, "%Y-%m-%d %H:%M"), ", ",
           paste(unique(vapply(perm.res, function(p) p@n.Permutations, integer(1))),
                 collapse = "/"), " permutations).")
    } else {
      ## checks
      for (i in seq_len(models)) {
        if (lavaan::lavInspect(fits[[i]], "ngroups") < 2) {
          stop("perm = TRUE needs multiple-group models (", model.names[i], " has one group).",
               call. = FALSE)
        }
        if (inherits(tryCatch(lavaan::lavInspect(fits[[i]], "data"), error = function(e) e),
                     "error")) {
          stop("perm = TRUE needs models fitted to raw data (", model.names[i],
               " was fitted to summary statistics).", call. = FALSE)
        }
      }
      if (is.null(ncpus)) ncpus <- max(1L, parallel::detectCores() - 1L)
      if (is.null(parallelType)) {
        parallelType <- if (ncpus < 2) "none" else
          if (.Platform$OS.type == "windows") "snow" else "multicore"
      }
      if (parallelType == "none") {
        set.seed(iseed)
      } else if (!exists(".Random.seed", envir = globalenv())) {
        stats::runif(1)  # permuteMeasEq() needs an initialised RNG in a fresh session
      }
      message("Running permutation tests (semTools::permuteMeasEq): ", models - 1,
              " comparison(s) x ", nPermute, " permutations, parallelType = \"",
              parallelType, "\"", if (parallelType != "none") paste0(" on ", ncpus, " cores"),
              ". This can take a while...")
      t0 <- Sys.time()
      ## one PSOCK cluster for all comparisons (instead of one per comparison)
      cl <- NULL
      if (parallelType == "snow" && is.null(perm.args$cl)) {
        cl <- parallel::makePSOCKcluster(ncpus)
        on.exit(parallel::stopCluster(cl), add = TRUE)
      }
      ## permuteMeasEq() refits the models with lavaan::update(), which re-evaluates
      ## each model's original call. On parallel workers, objects from the user's
      ## session used in that call (e.g., model = as.character(syntax), ordered = vars)
      ## do not exist, so every refit fails. Insert their values into the call instead.
      inline.call <- function(f) {
        cl0 <- f@call
        for (a in setdiff(names(cl0)[-1], c("", "data"))) {
          v <- tryCatch(eval(cl0[[a]], caller.env), error = function(e) e)
          if (inherits(v, "error")) {
            if (a == "model") {  # syntax not reachable: use the parameter table
              v <- lavaan::parTable(f); v$est <- NULL; v$se <- NULL
            } else next
          }
          if (!is.null(v)) cl0[[a]] <- v
        }
        f@call <- cl0
        f
      }
      perm.fits <- lapply(fits, inline.call)
      perm.res <- lapply(2:models, function(i) {
        con <- perm.fits[[i]]; uncon <- perm.fits[[i - 1]]
        pm <- function(...) semTools::permuteMeasEq(con = con, uncon = uncon, ...)
        tryCatch(withCallingHandlers(
          do.call(pm, c(list(nPermute = nPermute, modelType = "mgcfa",
                             AFIs = unname(afis[[i - 1]]),
                             showProgress = parallelType == "none" && interactive(),
                             parallelType = parallelType, ncpus = ncpus, iseed = iseed),
                        if (!is.null(cl)) list(cl = cl), perm.args)),
          ## semTools' long notice about RNGkind (repeated per comparison)
          message = function(m) {
            if (grepl("RNGkind", conditionMessage(m))) invokeRestart("muffleMessage")
          }), error = function(e) {
            stop("semTools::permuteMeasEq() failed for ", pair.names[i - 1], ": ",
                 conditionMessage(e), "\nIf the error mentions 'out0', refitting the ",
                 "models to permuted data failed (try parallelType = \"none\" to see why).",
                 call. = FALSE)
          })
      })
      el <- difftime(Sys.time(), t0, units = "mins")
      note("Permutation tests: ", nPermute, " permutations per comparison (semTools::permuteMeasEq; ",
           "iseed = ", iseed, "), ", format(round(el, 1)), ".")
      if (!is.null(perm.file)) {
        saveRDS(list(created = Sys.time(), model.names = model.names, type = mtype,
                     nPermute = nPermute, iseed = iseed, results = perm.res), perm.file)
        note("Permutation results saved to '", perm.file, "'.")
      }
    }
    ## p-values (rows = models, first row NA)
    pp <- matrix(NA_real_, models, 5, dimnames = list(NULL, c("chisq", "cfi", "tli", "rmsea", "srmr")))
    for (k in seq_len(models - 1)) {
      p <- perm.res[[k]]
      pv <- p@AFI.pval[unname(afis[[k]])]
      pp[k + 1, names(afis[[k]])] <- pv
      nconv <- p@n.Converged
      if (length(nconv) && nconv < p@n.Permutations) {
        note("Permutations for ", pair.names[k], ": only ", nconv, " of ", p@n.Permutations,
             " converged.")
      }
    }
  }

  ## print the notes (above the output)
  if (length(notes) > 0) message(paste0("Note: ", notes, collapse = "\n"))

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
  ptxt <- function(p) if (is.na(p)) "= NA" else if (p < .001) "< 0.001" else paste0("= ", fmt(p, 3))

  if (output == "text") {
    lines <- vapply(seq_len(models), function(i) {
      v <- vals[[i]]
      parts <- character(0)
      if (x2) {
        parts <- c(parts, paste0("x2(", v[["df"]], ") = ", fmt(v[["chisq"]], 1),
                                 ", p ", ptxt(v[["pvalue"]])))
      }
      if (bic) parts <- c(parts, paste0("BIC = ", fmt(v[["bic"]], 1)))
      if (aic) parts <- c(parts, paste0("AIC = ", fmt(v[["aic"]], 1)))
      ## " (dCFI = -0.012, perm. p = 0.034)" etc. for models after the first
      dtxt <- function(k, lab) {
        if (!afi.diff || i == 1) return("")
        x <- afi.d[i, k]
        paste0(" (d", lab, " = ", if (!is.na(x) && x > 0) "+" else "", fmt(x, 3),
               if (perm) paste0(", perm. p ", ptxt(pp[i, k])), ")")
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
        parts <- c(parts, paste0("dx2(", d[["ddf"]], ") = ", fmt(d[["dchisq"]], 1),
                                 ", p ", ptxt(d[["dpvalue"]]),
                                 if (perm) paste0(" (perm. p ", ptxt(pp[i, "chisq"]), ")")))
        if (show.d && d.na[i - 1] == "") {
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
    add.d <- function(k, lab) {
      if (afi.diff) cols[[paste0("d", lab)]] <<- round(afi.d[, k], 3)
      if (perm) cols[[paste0("p.d", lab)]] <<- round(pp[, k], 3)
    }
    if (cfi) {
      cols$CFI <- round(V[, "cfi"], 3)
      add.d("cfi", "CFI")
    }
    if (tli) {
      cols$TLI <- round(V[, "tli"], 3)
      add.d("tli", "TLI")
    }
    if (rmsea) {
      cols$RMSEA <- round(V[, "rmsea"], 3)
      if (rmsea.ci) {
        cols$lower <- round(V[, "rmsea.ci.lower"], 3)
        cols$upper <- round(V[, "rmsea.ci.upper"], 3)
      }
      add.d("rmsea", "RMSEA")
    }
    if (srmr) {
      cols$SRMR <- round(V[, "srmr"], 3)
      add.d("srmr", "SRMR")
    }
    if (nested) {
      N <- do.call(rbind, nest)
      cols$dx2 <- round(N[, "dchisq"], 1)
      cols$ddf <- N[, "ddf"]
      cols$dp <- round(N[, "dpvalue"], 3)
      if (perm) cols$dp.perm <- round(pp[, "chisq"], 3)
      if (show.d) {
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
