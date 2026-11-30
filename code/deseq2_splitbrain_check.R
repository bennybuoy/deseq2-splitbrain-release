#!/usr/bin/env Rscript
# ==============================================================================
# deseq2_splitbrain_check.R
#
# Standalone diagnostic and replacement-consistent workaround for the DESeq2
# lfcShrink() Cook's-replacement count-assay mismatch ("split-brain" /
# mixed-provenance output) affecting type = "apeglm" and type = "normal"
# whenever any model-matrix cell has n >= 7 replicates
# (minReplicatesForReplace = 7).
#
# Usage in R:
#   source("deseq2_splitbrain_check.R")
#   resultsNames(dds)
#   audit <- audit_lfcShrink_consistency(
#     dds,
#     coef = "condition_B_vs_A",
#     type = "apeglm"
#   )
#   audit$summary                      # Headline diagnostics (replaced-gene scope)
#   audit$sign_flips                   # Significant directional reversals
#   res_clean <- audit$consistent_res  # Replacement-consistent DESeqResults
#
# Self-test from shell:
#   Rscript deseq2_splitbrain_check.R --selftest
# ==============================================================================

#' Audit and repair DESeq2 lfcShrink() Cook's-replacement consistency
#'
#' Checks whether a fitted Wald `DESeqDataSet` contains Cook-replaced counts
#' (`assays(dds)[["replaceCounts"]]`), compares default `lfcShrink()` (which
#' reads unreplaced raw counts while reusing outlier-cleaned dispersions and
#' rescued Wald inputs) against replacement-consistent `lfcShrink()` on a safe
#' copy without mutating `dds`, reports directional reversals and large LFC
#' shifts on a single consistent replaced-gene scope, and returns the
#' replacement-consistent `DESeqResults` object.
#'
#' Significance semantics match the requested inference mode:
#' - Standard zero-threshold Wald (`lfcThreshold == 0`, `svalue == FALSE`):
#'   selects significant genes using `wald_padj < padj_cutoff` from `res` (or
#'   `results(dds, name = coef, alpha = alpha)`).
#' - Posterior s-values (`type == "apeglm"` with `svalue == TRUE` or
#'   `lfcThreshold > 0` FSOS): returns `default_svalue` and `consistent_svalue`
#'   alongside the separate `wald_padj` column and selects significant genes
#'   using `default_svalue < svalue_cutoff | consistent_svalue < svalue_cutoff`.
#' - Thresholded normal (`type == "normal"` with `lfcThreshold > 0`): returns
#'   `default_padj` and `consistent_padj` from the nested threshold fits
#'   alongside the separate zero-threshold `wald_padj` column and selects
#'   significant genes using `default_padj < padj_cutoff | consistent_padj < padj_cutoff`.
#'
#' Directional flip semantics:
#' - `sign_flip_raw`: both estimates finite and strictly opposite nonzero signs
#'   (`default_lfc * consistent_lfc < 0`).
#' - `sign_flip`: `sign_flip_raw` AND both arms meet the magnitude floor
#'   (`abs(default_lfc) >= lfc_floor & abs(consistent_lfc) >= lfc_floor`).
#' - `near_zero_flip`: `sign_flip_raw` where at least one arm has
#'   `abs(lfc) < lfc_floor` (reported separately as `n_near_zero_flips`).
#'
#' @param dds A fitted Wald `DESeqDataSet` returned by `DESeq(dds, test = "Wald")`
#'   with `betaPrior = FALSE`. LRT fits and `betaPrior = TRUE` fits are rejected.
#' @param coef Single exact character name in `resultsNames(dds)` (recommended,
#'   especially for multifactor designs) or single finite positive integer index
#'   in `seq_along(resultsNames(dds))`.
#' @param type Character; `"apeglm"` (default) or `"normal"`.
#' @param res Optional `DESeqResults` object aligned to `dds` and `coef` (for
#'   example, produced by a custom `results(dds, name = coef, ...)` call with
#'   custom `alpha`, independent filtering, or `IHW::ihw`). Passed to both arms
#'   for a controlled comparison. If `NULL` (default), computed once via
#'   `DESeq2::results(dds, name = coef_name, alpha = alpha)`.
#' @param alpha Numeric in `(0, 1)` passed to `DESeq2::results()` when
#'   `res = NULL` (default `0.1`, matching DESeq2). Ignored when `res` is
#'   supplied.
#' @param padj_cutoff Single finite numeric in `[0, 1]` used for adjusted
#'   p-value significance selection (default `0.05`).
#' @param svalue_cutoff Single finite numeric in `[0, 1]` used for s-value /
#'   FSOS significance selection when `svalue = TRUE` or `lfcThreshold > 0`
#'   with `type = "apeglm"` (default `0.005`).
#' @param delta_cutoff Single finite nonnegative numeric threshold on
#'   `|consistent_lfc - default_lfc|` for flagging large magnitude shifts
#'   (default `0.5`).
#' @param lfc_floor Single finite nonnegative numeric magnitude floor required
#'   in both arms (`abs(default_lfc) >= lfc_floor & abs(consistent_lfc) >= lfc_floor`)
#'   for a sign change to count as a meaningful `sign_flip` rather than a
#'   `near_zero_flip` (default `0.05`; set to `0` to include all nonzero sign
#'   changes).
#' @param lfcThreshold Single finite nonnegative numeric LFC threshold forwarded
#'   to `DESeq2::lfcShrink()` (default `0`).
#' @param svalue Single logical forwarded to `DESeq2::lfcShrink()` (default
#'   `FALSE`; only supported for `type = "apeglm"`).
#' @param apeAdapt Single logical forwarded to `DESeq2::lfcShrink()` when
#'   `type = "apeglm"` (default `TRUE`).
#' @param quiet Single logical; suppress printed summary if `TRUE` (default
#'   `FALSE`).
#' @param ... Additional arguments forwarded to `DESeq2::lfcShrink()` (e.g.,
#'   `apeMethod`, `parallel`, `BPPARAM`, `prior.control`). Result-shape and
#'   unsupported scope arguments (`contrast`, `returnList = TRUE`, non-DataFrame
#'   `format`) are explicitly rejected.
#'
#' @return A named list with elements:
#'   - `consistent_res`: Replacement-consistent `DESeqResults` object.
#'   - `default_res`: Default `lfcShrink()` `DESeqResults` object.
#'   - `audit_table`: Data frame of all genes with at least one Cook-replaced
#'     integer count, with `wald_mle`, `wald_padj`, arm LFCs, arm-specific
#'     `svalue`/`padj` columns when applicable, finite-pair status, and flip flags.
#'   - `sign_flips`: Subset of `audit_table` satisfying `sign_flip & sig_any`.
#'   - `summary`: Named list of headline diagnostic counts on the exact same
#'     replaced-gene scope as `audit_table` and `sign_flips`.
audit_lfcShrink_consistency <- function(dds,
                                        coef,
                                        type = c("apeglm", "normal"),
                                        res = NULL,
                                        alpha = 0.1,
                                        padj_cutoff = 0.05,
                                        svalue_cutoff = 0.005,
                                        delta_cutoff = 0.5,
                                        lfc_floor = 0.05,
                                        lfcThreshold = 0,
                                        svalue = FALSE,
                                        apeAdapt = TRUE,
                                        quiet = FALSE,
                                        ...) {
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("Package 'DESeq2' is required.", call. = FALSE)
  }
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Package 'SummarizedExperiment' is required.", call. = FALSE)
  }
  if (!requireNamespace("S4Vectors", quietly = TRUE)) {
    stop("Package 'S4Vectors' is required.", call. = FALSE)
  }
  if (!inherits(dds, "DESeqDataSet")) {
    stop("'dds' must be a fitted DESeqDataSet.", call. = FALSE)
  }

  type <- match.arg(type)
  if (type == "apeglm" && !requireNamespace("apeglm", quietly = TRUE)) {
    stop("Package 'apeglm' is required for type = 'apeglm'.", call. = FALSE)
  }

  # Validate scalar parameters
  .validate_scalar_num(alpha, "alpha", min_val = 0, max_val = 1,
                       strict_min = TRUE, strict_max = TRUE)
  .validate_scalar_num(padj_cutoff, "padj_cutoff", min_val = 0, max_val = 1)
  .validate_scalar_num(svalue_cutoff, "svalue_cutoff", min_val = 0, max_val = 1)
  .validate_scalar_num(delta_cutoff, "delta_cutoff", min_val = 0, max_val = Inf)
  .validate_scalar_num(lfc_floor, "lfc_floor", min_val = 0, max_val = Inf)
  .validate_scalar_num(lfcThreshold, "lfcThreshold", min_val = 0, max_val = Inf)
  .validate_scalar_lgl(svalue, "svalue")
  .validate_scalar_lgl(apeAdapt, "apeAdapt")
  .validate_scalar_lgl(quiet, "quiet")

  # Reject unsupported ... arguments before touching DESeq2
  dots <- list(...)
  dot_names <- names(dots)
  if (is.null(dot_names)) {
    dot_names <- character(length(dots))
  }
  if ("contrast" %in% dot_names) {
    stop(
      "'contrast' is not supported by audit_lfcShrink_consistency(). ",
      "apeglm requires a single 'coef' from resultsNames(dds); relevel factors ",
      "or reparameterize the design and refit when a different contrast is needed.",
      call. = FALSE
    )
  }
  if ("returnList" %in% dot_names) {
    if (!identical(dots[["returnList"]], FALSE)) {
      stop(
        "'returnList' must be FALSE; audit_lfcShrink_consistency() requires ",
        "DESeqResults objects from both shrinkage arms.",
        call. = FALSE
      )
    }
    dots[["returnList"]] <- NULL
  }
  if ("format" %in% dot_names) {
    if (!identical(dots[["format"]], "DataFrame")) {
      stop(
        "'format' must be 'DataFrame'; non-DESeqResults formats ",
        "(e.g., 'GRanges', 'GRangesList') are not supported by ",
        "audit_lfcShrink_consistency().",
        call. = FALSE
      )
    }
    dots[["format"]] <- NULL
  }

  if (type == "normal" && isTRUE(svalue)) {
    stop(
      "'svalue = TRUE' is not supported for type = 'normal' in DESeq2::lfcShrink(). ",
      "Use type = 'apeglm' for posterior s-value / FSOS inference.",
      call. = FALSE
    )
  }

  # Reject betaPrior = TRUE objects (unsupported by lfcShrink)
  if (isTRUE(attr(dds, "betaPrior"))) {
    stop(
      "'dds' was fitted with betaPrior = TRUE. lfcShrink() is only supported ",
      "downstream of DESeq(..., betaPrior = FALSE).",
      call. = FALSE
    )
  }

  # Reject LRT fits (omnibus test, not a signed Wald test for a single coef)
  dds_mcols <- S4Vectors::mcols(dds)
  mcol_meta_desc <- tryCatch(
    as.character(S4Vectors::mcols(dds_mcols)$description),
    error = function(e) character(0)
  )
  mcol_direct_desc <- if ("description" %in% names(dds_mcols)) {
    as.character(dds_mcols$description)
  } else {
    character(0)
  }
  is_lrt <- identical(attr(dds, "test"), "LRT") ||
    any(c("LRTStatistic", "LRTPvalue") %in% names(dds_mcols)) ||
    any(grepl("\\bLRT\\b", c(mcol_meta_desc, mcol_direct_desc)))
  if (is_lrt) {
    stop(
      "LRT-fitted DESeqDataSet detected. LRT p-values test an omnibus ",
      "full-vs-reduced model comparison rather than a signed Wald test for a ",
      "single coefficient; refit with DESeq(dds, test = 'Wald') before running ",
      "audit_lfcShrink_consistency().",
      call. = FALSE
    )
  }

  # Check that dds is fitted and has dispersions
  rnames <- DESeq2::resultsNames(dds)
  if (length(rnames) == 0L) {
    stop("'dds' has not been fitted yet; run DESeq(dds) first.", call. = FALSE)
  }
  if (is.null(DESeq2::dispersions(dds))) {
    stop("'dds' has no dispersion estimates; run DESeq(dds) first.", call. = FALSE)
  }

  # Strict validation of coef (exact character name OR single finite positive integer)
  if (missing(coef) || is.null(coef)) {
    stop(
      sprintf(
        "'coef' is required; choose an exact name or integer index from resultsNames(dds): %s",
        paste(sprintf("%d='%s'", seq_along(rnames), rnames), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if (is.character(coef)) {
    if (length(coef) != 1L || is.na(coef) || !(coef %in% rnames)) {
      stop(
        sprintf(
          "Invalid character 'coef'; must be a single exact name in resultsNames(dds): %s",
          paste(sprintf("'%s'", rnames), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    coef_name <- coef
    coef_index <- match(coef_name, rnames)
  } else if (is.numeric(coef) && !is.logical(coef)) {
    if (length(coef) != 1L || !is.finite(coef) ||
        coef != floor(coef) || coef < 1 || coef > length(rnames)) {
      stop(
        sprintf(
          "Invalid numeric 'coef'; must be a single finite integer in 1..%d (resultsNames(dds): %s).",
          length(rnames), paste(sprintf("'%s'", rnames), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    coef_index <- as.integer(coef)
    coef_name <- rnames[coef_index]
  } else {
    stop(
      "'coef' must be a single exact character name in resultsNames(dds) or a single finite positive integer.",
      call. = FALSE
    )
  }

  # Validate or build the shared base DESeqResults object
  if (!is.null(res)) {
    if (!inherits(res, "DESeqResults")) {
      stop("'res' must be a DESeqResults object.", call. = FALSE)
    }
    if (nrow(res) != nrow(dds) || !identical(rownames(res), rownames(dds))) {
      stop("'res' must have identical rows and rownames to 'dds'.", call. = FALSE)
    }
    req_cols <- c("baseMean", "log2FoldChange", "lfcSE")
    if (!all(req_cols %in% colnames(res))) {
      stop(
        sprintf("'res' is missing required column(s): %s",
                paste(setdiff(req_cols, colnames(res)), collapse = ", ")),
        call. = FALSE
      )
    }
    res_desc_all <- tryCatch(
      as.character(S4Vectors::mcols(res)$description),
      error = function(e) character(0)
    )
    if (any(grepl("\\bLRT\\b", res_desc_all))) {
      stop(
        "'res' appears to contain LRT omnibus p-values rather than a Wald test ",
        "for a single coefficient.",
        call. = FALSE
      )
    }
    res_desc2 <- if (length(res_desc_all) >= 2L) res_desc_all[2L] else NA_character_
    if (!is.na(res_desc2) && grepl("^log2 fold change \\(MLE\\): ", res_desc2)) {
      incoming_coef <- gsub(" ", "_", sub("^log2 fold change \\(MLE\\): ", "", res_desc2))
      if (!identical(incoming_coef, coef_name)) {
        stop(
          sprintf(
            "'res' is for coefficient '%s', which does not match coef = '%s'.",
            incoming_coef, coef_name
          ),
          call. = FALSE
        )
      }
    }
    base_res <- res
    res_source <- "user_supplied"
  } else {
    base_res <- DESeq2::results(dds, name = coef_name, alpha = alpha)
    res_source <- "results_internal"
  }

  # Distinct replacement metadata diagnostics (missing columns reported as NA_integer_)
  cd <- SummarizedExperiment::colData(dds)
  n_replaceable_samples <- if ("replaceable" %in% names(cd)) {
    as.integer(sum(isTRUE_vec(cd$replaceable)))
  } else {
    NA_integer_
  }
  n_replaceable <- if ("replaceable" %in% names(dds_mcols)) {
    as.integer(sum(isTRUE_vec(dds_mcols$replaceable)))
  } else {
    NA_integer_
  }
  n_replace_flagged_genes <- if ("replace" %in% names(dds_mcols)) {
    as.integer(sum(isTRUE_vec(dds_mcols$replace)))
  } else {
    NA_integer_
  }

  has_replace_assay <- "replaceCounts" %in% SummarizedExperiment::assayNames(dds)

  # Determine effective significance mode
  use_svalue <- (type == "apeglm") && (isTRUE(svalue) || lfcThreshold > 0)
  use_threshold_normal <- (type == "normal") && (lfcThreshold > 0)
  sig_rule <- if (use_svalue && lfcThreshold > 0) {
    "fsos_svalue_any_arm"
  } else if (use_svalue) {
    "svalue_any_arm"
  } else if (use_threshold_normal) {
    "threshold_padj_any_arm"
  } else {
    "wald_padj"
  }
  sig_cutoff <- if (use_svalue) svalue_cutoff else padj_cutoff

  # Helper to invoke DESeq2::lfcShrink cleanly with verified shared arguments
  run_shrink <- function(obj) {
    call_args <- c(
      list(
        dds = obj,
        coef = coef_name,
        res = base_res,
        type = type,
        lfcThreshold = lfcThreshold,
        svalue = svalue,
        returnList = FALSE,
        format = "DataFrame",
        quiet = TRUE
      ),
      if (type == "apeglm") list(apeAdapt = apeAdapt) else list(),
      dots
    )
    suppressMessages(do.call(DESeq2::lfcShrink, call_args))
  }

  # Check actual changed integer cells before running a second shrinkage fit
  replaced_idx <- integer(0)
  diff_cells <- integer(nrow(dds))
  rep_mat <- NULL
  if (has_replace_assay) {
    raw_mat <- DESeq2::counts(dds, normalized = FALSE, replaced = FALSE)
    rep_mat <- DESeq2::counts(dds, normalized = FALSE, replaced = TRUE)
    diff_cells <- as.integer(rowSums(raw_mat != rep_mat, na.rm = TRUE))
    replaced_idx <- which(diff_cells > 0L)
  }

  # Run default shrinkage once
  default_res <- run_shrink(dds)

  # Fast path when no Cook's replacement assay exists OR zero cells changed
  if (!has_replace_assay || length(replaced_idx) == 0L) {
    empty_df <- .make_empty_audit_table(
      use_svalue = use_svalue,
      use_threshold_normal = use_threshold_normal
    )
    summary_list <- list(
      coef = coef_name,
      coef_index = coef_index,
      type = type,
      res_source = res_source,
      alpha = if (is.null(res)) alpha else NA_real_,
      lfcThreshold = lfcThreshold,
      svalue = use_svalue,
      apeAdapt = if (type == "apeglm") apeAdapt else NA,
      sig_rule = sig_rule,
      sig_cutoff = sig_cutoff,
      padj_cutoff = padj_cutoff,
      svalue_cutoff = svalue_cutoff,
      delta_cutoff = delta_cutoff,
      lfc_floor = lfc_floor,
      flip_rule = "both_arms_ge_lfc_floor",
      scope = "replaced_genes",
      n_samples = ncol(dds),
      n_replaceable_samples = n_replaceable_samples,
      n_replaceable = n_replaceable,
      n_replace_flagged_genes = n_replace_flagged_genes,
      has_replaceCounts = has_replace_assay,
      n_genes_replaced = 0L,
      n_cells_replaced = 0L,
      n_both_finite = 0L,
      n_default_only_finite = 0L,
      n_consistent_only_finite = 0L,
      n_both_nonfinite = 0L,
      n_sign_flips_raw = 0L,
      n_sign_flips_all = 0L,
      n_sign_flips_sig = 0L,
      n_near_zero_flips = 0L,
      n_near_zero_flips_sig = 0L,
      n_large_delta_sig = 0L,
      max_abs_delta_lfc = 0
    )
    if (!quiet) {
      rep_sample_str <- if (is.na(n_replaceable_samples)) {
        "unknown"
      } else {
        sprintf("%d/%d", n_replaceable_samples, ncol(dds))
      }
      message(sprintf(
        "[DESeq2 consistency audit] OK: 0 Cook-replaced genes (replaceable samples: %s). Default %s output is already consistent.",
        rep_sample_str, type
      ))
    }
    return(list(
      consistent_res = default_res,
      default_res = default_res,
      audit_table = empty_df,
      sign_flips = empty_df,
      summary = summary_list
    ))
  }

  # Safe copy with replaced counts assigned prior to shrinkage (never mutates caller's dds)
  dds_rep <- dds
  DESeq2::counts(dds_rep) <- rep_mat
  consistent_res <- run_shrink(dds_rep)

  # Extract vectors strictly on the replaced-gene scope (identical for summary, audit_table, sign_flips)
  def_lfc <- as.numeric(default_res$log2FoldChange[replaced_idx])
  con_lfc <- as.numeric(consistent_res$log2FoldChange[replaced_idx])
  mle_lfc <- as.numeric(base_res$log2FoldChange[replaced_idx])
  wald_padj_vec <- if ("padj" %in% colnames(base_res)) {
    as.numeric(base_res$padj[replaced_idx])
  } else {
    rep(NA_real_, length(replaced_idx))
  }

  # Non-finite pair accounting
  def_fin <- is.finite(def_lfc)
  con_fin <- is.finite(con_lfc)
  both_fin <- def_fin & con_fin
  def_only_fin <- def_fin & !con_fin
  con_only_fin <- !def_fin & con_fin
  both_nonfin <- !def_fin & !con_fin
  finite_status <- ifelse(
    both_fin, "both_finite",
    ifelse(def_only_fin, "default_only_finite",
           ifelse(con_only_fin, "consistent_only_finite", "both_nonfinite"))
  )

  # Mode-matched significance masks (never substituting zero-null Wald padj for FSOS/svalue/thresholded normal)
  if (use_svalue) {
    def_sval <- as.numeric(default_res$svalue[replaced_idx])
    con_sval <- as.numeric(consistent_res$svalue[replaced_idx])
    sig_default <- !is.na(def_sval) & (def_sval < svalue_cutoff)
    sig_consistent <- !is.na(con_sval) & (con_sval < svalue_cutoff)
    sig_any <- sig_default | sig_consistent
  } else if (use_threshold_normal) {
    def_padj <- as.numeric(default_res$padj[replaced_idx])
    con_padj <- as.numeric(consistent_res$padj[replaced_idx])
    sig_default <- !is.na(def_padj) & (def_padj < padj_cutoff)
    sig_consistent <- !is.na(con_padj) & (con_padj < padj_cutoff)
    sig_any <- sig_default | sig_consistent
  } else {
    sig_default <- !is.na(wald_padj_vec) & (wald_padj_vec < padj_cutoff)
    sig_consistent <- sig_default
    sig_any <- sig_default
  }

  # Directional reversals with explicit magnitude floor
  sign_flip_raw <- both_fin & (def_lfc * con_lfc < 0)
  meets_floor <- both_fin & (abs(def_lfc) >= lfc_floor) & (abs(con_lfc) >= lfc_floor)
  sign_flip <- sign_flip_raw & meets_floor
  near_zero_flip <- sign_flip_raw & !meets_floor

  sign_flip_sig <- sign_flip & sig_any
  near_zero_flip_sig <- near_zero_flip & sig_any

  delta_vec <- ifelse(both_fin, con_lfc - def_lfc, NA_real_)
  large_delta_sig <- both_fin & sig_any & (abs(delta_vec) >= delta_cutoff)
  opposes_wald <- def_fin & is.finite(mle_lfc) & (def_lfc * mle_lfc < 0)

  # Assemble audit_table with mode-appropriate significance columns
  audit_table <- data.frame(
    gene = rownames(dds)[replaced_idx],
    baseMean = as.numeric(default_res$baseMean[replaced_idx]),
    n_replaced_cells = diff_cells[replaced_idx],
    wald_mle = mle_lfc,
    wald_padj = wald_padj_vec,
    default_lfc = def_lfc,
    consistent_lfc = con_lfc,
    delta_lfc = delta_vec,
    stringsAsFactors = FALSE
  )
  if (use_svalue) {
    audit_table$default_svalue <- def_sval
    audit_table$consistent_svalue <- con_sval
  } else if (use_threshold_normal) {
    audit_table$default_padj <- def_padj
    audit_table$consistent_padj <- con_padj
  }
  audit_table$sig_default <- sig_default
  audit_table$sig_consistent <- sig_consistent
  audit_table$sig_any <- sig_any
  audit_table$finite_status <- finite_status
  audit_table$sign_flip_raw <- sign_flip_raw
  audit_table$near_zero_flip <- near_zero_flip
  audit_table$sign_flip <- sign_flip
  audit_table$default_opposes_wald <- opposes_wald

  # Sort deterministically by |delta_lfc| descending, then best significance metric ascending
  rank_sig <- if (use_svalue) {
    pmin(def_sval, con_sval, na.rm = TRUE)
  } else if (use_threshold_normal) {
    pmin(def_padj, con_padj, na.rm = TRUE)
  } else {
    wald_padj_vec
  }
  rank_sig[!is.finite(rank_sig)] <- NA_real_
  ord <- order(-abs(audit_table$delta_lfc), rank_sig, audit_table$gene, na.last = TRUE)
  audit_table <- audit_table[ord, , drop = FALSE]
  rownames(audit_table) <- NULL

  sign_flips <- audit_table[audit_table$sign_flip & audit_table$sig_any, , drop = FALSE]
  rownames(sign_flips) <- NULL

  max_delta <- if (any(both_fin)) {
    max(abs(delta_vec[both_fin]))
  } else {
    0
  }

  summary_list <- list(
    coef = coef_name,
    coef_index = coef_index,
    type = type,
    res_source = res_source,
    alpha = if (is.null(res)) alpha else NA_real_,
    lfcThreshold = lfcThreshold,
    svalue = use_svalue,
    apeAdapt = if (type == "apeglm") apeAdapt else NA,
    sig_rule = sig_rule,
    sig_cutoff = sig_cutoff,
    padj_cutoff = padj_cutoff,
    svalue_cutoff = svalue_cutoff,
    delta_cutoff = delta_cutoff,
    lfc_floor = lfc_floor,
    flip_rule = "both_arms_ge_lfc_floor",
    scope = "replaced_genes",
    n_samples = ncol(dds),
    n_replaceable_samples = n_replaceable_samples,
    n_replaceable = n_replaceable,
    n_replace_flagged_genes = n_replace_flagged_genes,
    has_replaceCounts = TRUE,
    n_genes_replaced = length(replaced_idx),
    n_cells_replaced = as.integer(sum(diff_cells)),
    n_both_finite = as.integer(sum(both_fin)),
    n_default_only_finite = as.integer(sum(def_only_fin)),
    n_consistent_only_finite = as.integer(sum(con_only_fin)),
    n_both_nonfinite = as.integer(sum(both_nonfin)),
    n_sign_flips_raw = as.integer(sum(sign_flip_raw)),
    n_sign_flips_all = as.integer(sum(sign_flip)),
    n_sign_flips_sig = as.integer(sum(sign_flip_sig)),
    n_near_zero_flips = as.integer(sum(near_zero_flip)),
    n_near_zero_flips_sig = as.integer(sum(near_zero_flip_sig)),
    n_large_delta_sig = as.integer(sum(large_delta_sig)),
    max_abs_delta_lfc = max_delta
  )

  if (!quiet) {
    status_tag <- if (summary_list$n_sign_flips_sig > 0L || summary_list$n_large_delta_sig > 0L) {
      "WARNING"
    } else {
      "NOTE"
    }
    rep_sample_str <- if (is.na(n_replaceable_samples)) {
      "unknown"
    } else {
      sprintf("%d/%d", n_replaceable_samples, ncol(dds))
    }
    sig_label <- if (use_svalue) {
      sprintf("svalue < %.3g (either arm)", svalue_cutoff)
    } else if (use_threshold_normal) {
      sprintf("threshold padj < %.3g (either arm)", padj_cutoff)
    } else {
      sprintf("wald_padj < %.3g", padj_cutoff)
    }
    message(sprintf(
      "[DESeq2 consistency audit] %s (%s, coef='%s', lfcThreshold=%.3g, rule=%s):",
      status_tag, type, coef_name, lfcThreshold, sig_rule
    ))
    message(sprintf(
      "  Replaceable samples: %s | Replaced genes: %d (%d cells) | Finite pairs: %d (def-only: %d, con-only: %d, neither: %d)",
      rep_sample_str, summary_list$n_genes_replaced, summary_list$n_cells_replaced,
      summary_list$n_both_finite, summary_list$n_default_only_finite,
      summary_list$n_consistent_only_finite, summary_list$n_both_nonfinite
    ))
    message(sprintf(
      "  Sign flips (|LFC| >= %.3g both arms; all / %s): %d / %d | Near-zero flips (all / sig): %d / %d",
      lfc_floor, sig_label, summary_list$n_sign_flips_all, summary_list$n_sign_flips_sig,
      summary_list$n_near_zero_flips, summary_list$n_near_zero_flips_sig
    ))
    message(sprintf(
      "  Large shifts (|delta| >= %.3g, %s): %d | Max |delta LFC|: %.3f",
      delta_cutoff, sig_label, summary_list$n_large_delta_sig, max_delta
    ))
    if (nrow(sign_flips) > 0L) {
      top_n <- min(5L, nrow(sign_flips))
      message("  Top significant sign-flipped genes (default -> consistent):")
      for (i in seq_len(top_n)) {
        r <- sign_flips[i, ]
        metric_str <- if (use_svalue) {
          sprintf("sval def=%.2e / con=%.2e, wald_padj=%.2e",
                  r$default_svalue, r$consistent_svalue, r$wald_padj)
        } else if (use_threshold_normal) {
          sprintf("padj def=%.2e / con=%.2e, wald_padj=%.2e",
                  r$default_padj, r$consistent_padj, r$wald_padj)
        } else {
          sprintf("wald_padj=%.2e", r$wald_padj)
        }
        message(sprintf(
          "    - %s: default %+.3f -> consistent %+.3f (Wald MLE %+.3f, %s)",
          r$gene, r$default_lfc, r$consistent_lfc, r$wald_mle, metric_str
        ))
      }
    }
    message("  Use audit$consistent_res for replacement-consistent shrunken fold changes.")
  }

  list(
    consistent_res = consistent_res,
    default_res = default_res,
    audit_table = audit_table,
    sign_flips = sign_flips,
    summary = summary_list
  )
}

# Internal helpers -------------------------------------------------------------

isTRUE_vec <- function(x) {
  !is.na(x) & as.logical(x)
}

.validate_scalar_num <- function(x, name, min_val = -Inf, max_val = Inf,
                                 strict_min = FALSE, strict_max = FALSE) {
  ok <- is.numeric(x) && !is.logical(x) && length(x) == 1L && is.finite(x)
  if (!ok) {
    stop(sprintf("'%s' must be a single finite numeric scalar.", name), call. = FALSE)
  }
  too_low <- if (strict_min) x <= min_val else x < min_val
  too_high <- if (strict_max) x >= max_val else x > max_val
  if (too_low || too_high) {
    lo_br <- if (strict_min) "(" else "["
    hi_br <- if (strict_max) ")" else "]"
    stop(
      sprintf("'%s' must lie in %s%s, %s%s.", name, lo_br, min_val, max_val, hi_br),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.validate_scalar_lgl <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("'%s' must be a single non-NA logical scalar (TRUE or FALSE).", name), call. = FALSE)
  }
  invisible(TRUE)
}

.make_empty_audit_table <- function(use_svalue = FALSE, use_threshold_normal = FALSE) {
  df <- data.frame(
    gene = character(0),
    baseMean = numeric(0),
    n_replaced_cells = integer(0),
    wald_mle = numeric(0),
    wald_padj = numeric(0),
    default_lfc = numeric(0),
    consistent_lfc = numeric(0),
    delta_lfc = numeric(0),
    stringsAsFactors = FALSE
  )
  if (use_svalue) {
    df$default_svalue <- numeric(0)
    df$consistent_svalue <- numeric(0)
  } else if (use_threshold_normal) {
    df$default_padj <- numeric(0)
    df$consistent_padj <- numeric(0)
  }
  df$sig_default <- logical(0)
  df$sig_consistent <- logical(0)
  df$sig_any <- logical(0)
  df$finite_status <- character(0)
  df$sign_flip_raw <- logical(0)
  df$near_zero_flip <- logical(0)
  df$sign_flip <- logical(0)
  df$default_opposes_wald <- logical(0)
  df
}

# Standalone verification self-test --------------------------------------------
.expect_error <- function(expr, pattern, label) {
  caught <- tryCatch(
    {
      force(expr)
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  if (is.null(caught)) {
    stop(sprintf("Self-test FAILED [%s]: expected an error matching '%s', but none was thrown.",
                 label, pattern), call. = FALSE)
  }
  if (!grepl(pattern, caught, ignore.case = TRUE)) {
    stop(sprintf("Self-test FAILED [%s]: error '%s' did not match pattern '%s'.",
                 label, caught, pattern), call. = FALSE)
  }
  invisible(caught)
}

.assert_scope_invariants <- function(audit, label) {
  s <- audit$summary
  at <- audit$audit_table
  sf <- audit$sign_flips
  stopifnot(
    identical(s$scope, "replaced_genes"),
    nrow(at) == s$n_genes_replaced,
    nrow(sf) == s$n_sign_flips_sig,
    sum(at$sign_flip) == s$n_sign_flips_all,
    sum(at$sign_flip_raw) == s$n_sign_flips_raw,
    sum(at$near_zero_flip) == s$n_near_zero_flips,
    (s$n_both_finite + s$n_default_only_finite +
       s$n_consistent_only_finite + s$n_both_nonfinite) == s$n_genes_replaced
  )
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if ("--selftest" %in% args) {
    suppressPackageStartupMessages(library(DESeq2))
    deseq2_ver <- as.character(packageVersion("DESeq2"))
    apeglm_ver <- as.character(packageVersion("apeglm"))
    message(sprintf("=== deseq2_splitbrain_check.R --selftest (DESeq2 %s, apeglm %s) ===",
                    deseq2_ver, apeglm_ver))

    # (a) Seeded 10-vs-10 fixture with 10 planted spikes + raw counts immutability
    message("[1/8] Seeded 10-vs-10 fixture (apeglm & normal, gene1 exact checks, raw immutability)...")
    set.seed(1)
    d <- makeExampleDESeqDataSet(n = 1000, m = 20, betaSD = 0.5)
    y <- counts(d)
    set.seed(2)
    y[1:10, 1:10]  <- rnbinom(100, mu = 200, size = 10)
    y[1:10, 11:20] <- rnbinom(100, mu = 50, size = 10)
    y[1:10, 20]    <- 50000L
    storage.mode(y) <- "integer"
    counts(d) <- y
    d <- DESeq(d, quiet = TRUE)
    raw_before <- counts(d, normalized = FALSE, replaced = FALSE)

    res_ape <- audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "apeglm", quiet = TRUE)
    .assert_scope_invariants(res_ape, "10v10 apeglm")
    stopifnot(identical(counts(d, normalized = FALSE, replaced = FALSE), raw_before))
    stopifnot("gene1" %in% res_ape$audit_table$gene)
    g1_ape <- res_ape$audit_table[res_ape$audit_table$gene == "gene1", , drop = FALSE]

    if (abs(g1_ape$default_lfc - g1_ape$consistent_lfc) < 1e-6 && g1_ape$default_lfc < -1.5) {
      stop(sprintf(
        "UPSTREAM BEHAVIOR CHANGED in DESeq2 %s: default and consistent apeglm LFCs are identical (%.4f). Upstream may now use replaceCounts.",
        deseq2_ver, g1_ape$default_lfc
      ), call. = FALSE)
    }
    stopifnot(
      g1_ape$default_lfc > 4.5,
      g1_ape$consistent_lfc < -1.5,
      g1_ape$wald_mle < -1.5,
      isTRUE(g1_ape$sign_flip),
      "gene1" %in% res_ape$sign_flips$gene,
      res_ape$summary$n_sign_flips_sig >= 10L,
      res_ape$summary$n_replaceable_samples == 20L,
      is.na(res_ape$summary$n_replaceable)
    )

    # Integer coef matches exact character coef
    res_ape_int <- audit_lfcShrink_consistency(d, coef = 2L, type = "apeglm", quiet = TRUE)
    stopifnot(
      identical(res_ape_int$summary$coef, "condition_B_vs_A"),
      identical(res_ape_int$sign_flips$gene, res_ape$sign_flips$gene)
    )

    # Normal shrinkage on same fixture
    res_norm <- audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "normal", quiet = TRUE)
    .assert_scope_invariants(res_norm, "10v10 normal")
    g1_norm <- res_norm$audit_table[res_norm$audit_table$gene == "gene1", , drop = FALSE]
    stopifnot(
      g1_norm$default_lfc > 4.0,
      g1_norm$consistent_lfc < -1.5,
      res_norm$summary$n_sign_flips_sig >= 10L,
      identical(counts(d, normalized = FALSE, replaced = FALSE), raw_before)
    )

    # Explicit lfc_floor separation (floor = 2.0 classifies gene1 consistent ~ -1.76 as near_zero_flip)
    res_floor2 <- audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "apeglm",
                                              lfc_floor = 2.0, quiet = TRUE)
    .assert_scope_invariants(res_floor2, "lfc_floor=2.0")
    stopifnot(
      res_floor2$summary$n_near_zero_flips >= 1L,
      res_floor2$summary$n_sign_flips_all + res_floor2$summary$n_near_zero_flips ==
        res_floor2$summary$n_sign_flips_raw
    )
    message(sprintf("  PASS: gene1 apeglm default=%+.4f -> consistent=%+.4f (MLE=%+.4f, wald_padj=%.2e); normal default=%+.4f -> consistent=%+.4f; raw counts preserved.",
                    g1_ape$default_lfc, g1_ape$consistent_lfc, g1_ape$wald_mle, g1_ape$wald_padj,
                    g1_norm$default_lfc, g1_norm$consistent_lfc))

    # (b) n = 4 vs 4 zero-replacement fast path + missing replaceable metadata check
    message("[2/8] n = 4 vs 4 zero-replacement fast path & missing replaceable metadata...")
    set.seed(1)
    d_small <- makeExampleDESeqDataSet(n = 200, m = 8, betaSD = 0.5)
    d_small <- DESeq(d_small, quiet = TRUE)
    res_small <- audit_lfcShrink_consistency(d_small, coef = "condition_B_vs_A", type = "apeglm", quiet = TRUE)
    .assert_scope_invariants(res_small, "4v4 fast path")
    stopifnot(
      !res_small$summary$has_replaceCounts,
      res_small$summary$n_genes_replaced == 0L,
      is.na(res_small$summary$n_replaceable_samples),
      is.na(res_small$summary$n_replaceable),
      is.na(res_small$summary$n_replace_flagged_genes),
      identical(res_small$default_res, res_small$consistent_res)
    )
    # Also verify missing replaceable metadata on a replaced object reports NA_integer_
    d_no_rep_col <- d
    SummarizedExperiment::colData(d_no_rep_col)$replaceable <- NULL
    res_no_rep_col <- audit_lfcShrink_consistency(d_no_rep_col, coef = "condition_B_vs_A",
                                                  type = "apeglm", quiet = TRUE)
    stopifnot(
      is.na(res_no_rep_col$summary$n_replaceable_samples),
      is.na(res_no_rep_col$summary$n_replaceable),
      res_no_rep_col$summary$n_genes_replaced >= 10L
    )
    message("  PASS: 0-replacement fast path and NA_integer_ missing replaceable metadata verified.")

    # (c) Named multifactor coefficient (~ batch + condition)
    message("[3/8] Named multifactor coefficient (~ batch + condition, coef index 3)...")
    set.seed(10)
    d_mf <- makeExampleDESeqDataSet(n = 400, m = 32, betaSD = 0.5)
    SummarizedExperiment::colData(d_mf)$condition <- factor(rep(c("A", "B"), each = 16))
    SummarizedExperiment::colData(d_mf)$batch <- factor(rep(rep(c("b1", "b2"), each = 8), times = 2))
    design(d_mf) <- ~ batch + condition
    y_mf <- counts(d_mf)
    set.seed(11)
    y_mf[1:8, 1:16]  <- rnbinom(128, mu = 200, size = 10)
    y_mf[1:8, 17:32] <- rnbinom(128, mu = 50, size = 10)
    y_mf[1:8, 32]    <- 50000L
    storage.mode(y_mf) <- "integer"
    counts(d_mf) <- y_mf
    d_mf <- DESeq(d_mf, quiet = TRUE)
    stopifnot(identical(resultsNames(d_mf)[3], "condition_B_vs_A"))
    res_mf <- audit_lfcShrink_consistency(d_mf, coef = "condition_B_vs_A", type = "apeglm", quiet = TRUE)
    .assert_scope_invariants(res_mf, "multifactor")
    g1_mf <- res_mf$audit_table[res_mf$audit_table$gene == "gene1", , drop = FALSE]
    stopifnot(
      identical(res_mf$summary$coef, "condition_B_vs_A"),
      res_mf$summary$coef_index == 3L,
      g1_mf$default_lfc > 1.0,
      g1_mf$consistent_lfc < -1.0,
      res_mf$summary$n_sign_flips_sig >= 8L
    )
    message(sprintf("  PASS: multifactor coef='%s' (index %d), gene1 %+.4f -> %+.4f, %d sig flips.",
                    res_mf$summary$coef, res_mf$summary$coef_index,
                    g1_mf$default_lfc, g1_mf$consistent_lfc, res_mf$summary$n_sign_flips_sig))

    # (d) apeAdapt = FALSE
    message("[4/8] apeAdapt = FALSE...")
    res_noadapt <- audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "apeglm",
                                               apeAdapt = FALSE, quiet = TRUE)
    .assert_scope_invariants(res_noadapt, "apeAdapt=FALSE")
    g1_na <- res_noadapt$audit_table[res_noadapt$audit_table$gene == "gene1", , drop = FALSE]
    stopifnot(
      identical(res_noadapt$summary$apeAdapt, FALSE),
      g1_na$default_lfc > 4.0,
      g1_na$consistent_lfc < -1.5,
      res_noadapt$summary$n_sign_flips_sig >= 10L
    )
    message(sprintf("  PASS: apeAdapt=FALSE gene1 %+.4f -> %+.4f, %d sig flips.",
                    g1_na$default_lfc, g1_na$consistent_lfc, res_noadapt$summary$n_sign_flips_sig))

    # (e) Exact significance semantics: svalue = TRUE, apeglm FSOS (lfcThreshold = 0.5),
    #     and thresholded normal (lfcThreshold = 0.5)
    message("[5/8] Significance semantics: svalue=TRUE, apeglm FSOS (lfcThreshold=0.5), normal (lfcThreshold=0.5)...")
    res_sval <- audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "apeglm",
                                            svalue = TRUE, svalue_cutoff = 0.005, quiet = TRUE)
    .assert_scope_invariants(res_sval, "svalue=TRUE")
    stopifnot(
      identical(res_sval$summary$sig_rule, "svalue_any_arm"),
      all(c("default_svalue", "consistent_svalue", "wald_padj") %in% colnames(res_sval$audit_table)),
      !("padj" %in% colnames(res_sval$audit_table)),
      "gene1" %in% res_sval$sign_flips$gene,
      res_sval$summary$n_sign_flips_sig >= 10L
    )

    res_fsos <- audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "apeglm",
                                            lfcThreshold = 0.5, svalue_cutoff = 0.005, quiet = TRUE)
    .assert_scope_invariants(res_fsos, "apeglm FSOS lfcThreshold=0.5")
    stopifnot(
      identical(res_fsos$summary$sig_rule, "fsos_svalue_any_arm"),
      res_fsos$summary$svalue,
      res_fsos$summary$lfcThreshold == 0.5,
      all(c("default_svalue", "consistent_svalue", "wald_padj") %in% colnames(res_fsos$audit_table)),
      "gene1" %in% res_fsos$sign_flips$gene
    )

    res_norm_thr <- audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "normal",
                                                lfcThreshold = 0.5, padj_cutoff = 0.05, quiet = TRUE)
    .assert_scope_invariants(res_norm_thr, "normal lfcThreshold=0.5")
    g1_nt <- res_norm_thr$audit_table[res_norm_thr$audit_table$gene == "gene1", , drop = FALSE]
    stopifnot(
      identical(res_norm_thr$summary$sig_rule, "threshold_padj_any_arm"),
      all(c("default_padj", "consistent_padj", "wald_padj") %in% colnames(res_norm_thr$audit_table)),
      isTRUE(g1_nt$sig_consistent),
      "gene1" %in% res_norm_thr$sign_flips$gene,
      res_norm_thr$summary$n_sign_flips_sig >= 10L
    )
    message(sprintf("  PASS: svalue flips=%d, FSOS(T=0.5) flips=%d, normal(T=0.5) flips=%d (gene1 def_padj=%s, con_padj=%.2e).",
                    res_sval$summary$n_sign_flips_sig,
                    res_fsos$summary$n_sign_flips_sig,
                    res_norm_thr$summary$n_sign_flips_sig,
                    format(g1_nt$default_padj, digits = 3),
                    g1_nt$consistent_padj))

    # (f) Custom res passthrough & custom alpha passthrough
    message("[6/8] Custom res passthrough (independentFiltering=FALSE, custom alpha)...")
    custom_res <- results(d, name = "condition_B_vs_A", alpha = 0.01, independentFiltering = FALSE)
    res_custom <- audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "apeglm",
                                              res = custom_res, quiet = TRUE)
    .assert_scope_invariants(res_custom, "custom res")
    stopifnot(
      identical(res_custom$summary$res_source, "user_supplied"),
      identical(res_custom$consistent_res$padj, custom_res$padj),
      identical(res_custom$default_res$padj, custom_res$padj)
    )
    res_alpha <- audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "apeglm",
                                             alpha = 0.01, quiet = TRUE)
    stopifnot(
      res_alpha$summary$alpha == 0.01,
      S4Vectors::metadata(res_alpha$consistent_res)$alpha == 0.01
    )
    message("  PASS: custom res and alpha=0.01 preserved identically across both arms.")

    # (g) Normalization-factor offsets & non-finite (all-zero-after-replacement) accounting
    message("[7/8] Normalization-factor offsets & all-zero-after-replacement non-finite accounting...")
    d_off <- makeExampleDESeqDataSet(n = 300, m = 20, betaSD = 0.5)
    y_off <- counts(d_off)
    set.seed(21)
    y_off[1:5, 1:10]  <- rnbinom(50, mu = 200, size = 10)
    y_off[1:5, 11:20] <- rnbinom(50, mu = 50, size = 10)
    y_off[1:5, 20]    <- 50000L
    # Plant a gene whose sole nonzero count is an outlier that Cook-replaces to 0 (all-zero after replacement)
    y_off[6, ]        <- 0L
    y_off[6, 20]      <- 50000L
    storage.mode(y_off) <- "integer"
    counts(d_off) <- y_off
    set.seed(22)
    nf_mat <- matrix(runif(nrow(d_off) * ncol(d_off), min = 0.8, max = 1.25),
                     nrow = nrow(d_off), ncol = ncol(d_off))
    nf_mat <- nf_mat / exp(rowMeans(log(nf_mat)))
    normalizationFactors(d_off) <- nf_mat
    d_off <- DESeq(d_off, quiet = TRUE)
    res_off <- audit_lfcShrink_consistency(d_off, coef = "condition_B_vs_A", type = "apeglm", quiet = TRUE)
    .assert_scope_invariants(res_off, "offsets + all-zero")
    g6_off <- res_off$audit_table[res_off$audit_table$gene == "gene6", , drop = FALSE]
    stopifnot(
      res_off$summary$n_sign_flips_sig >= 5L,
      nrow(g6_off) == 1L,
      identical(g6_off$finite_status, "default_only_finite"),
      res_off$summary$n_default_only_finite >= 1L
    )
    message(sprintf("  PASS: offsets fit (%d sig flips); all-zero-after-replacement gene6 status='%s' (n_default_only_finite=%d).",
                    res_off$summary$n_sign_flips_sig, g6_off$finite_status,
                    res_off$summary$n_default_only_finite))

    # (h) Clean error checks on invalid inputs & unsupported scope
    message("[8/8] Input validation & scope guard errors (contrast, LRT, betaPrior, fractional coef, etc.)...")
    .expect_error(
      audit_lfcShrink_consistency(d, coef = "condition_B_vs_A",
                                  contrast = c("condition", "B", "A"), quiet = TRUE),
      "contrast", "reject contrast="
    )
    d_lrt <- DESeq(d_small, test = "LRT", reduced = ~ 1, quiet = TRUE)
    .expect_error(
      audit_lfcShrink_consistency(d_lrt, coef = "condition_B_vs_A", quiet = TRUE),
      "LRT|omnibus", "reject LRT fit"
    )
    d_bp <- d_small
    attr(d_bp, "betaPrior") <- TRUE
    .expect_error(
      audit_lfcShrink_consistency(d_bp, coef = "condition_B_vs_A", quiet = TRUE),
      "betaPrior", "reject betaPrior=TRUE"
    )
    .expect_error(
      audit_lfcShrink_consistency(d, coef = 2.5, quiet = TRUE),
      "integer", "reject fractional coef"
    )
    .expect_error(
      audit_lfcShrink_consistency(d, coef = 0, quiet = TRUE),
      "integer", "reject coef=0"
    )
    .expect_error(
      audit_lfcShrink_consistency(d, coef = "does_not_exist", quiet = TRUE),
      "exact name", "reject unknown coef"
    )
    .expect_error(
      audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", padj_cutoff = -0.05, quiet = TRUE),
      "padj_cutoff", "reject negative padj_cutoff"
    )
    .expect_error(
      audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", delta_cutoff = Inf, quiet = TRUE),
      "delta_cutoff", "reject non-finite delta_cutoff"
    )
    .expect_error(
      audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", lfc_floor = -0.1, quiet = TRUE),
      "lfc_floor", "reject negative lfc_floor"
    )
    .expect_error(
      audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", returnList = TRUE, quiet = TRUE),
      "returnList", "reject returnList=TRUE"
    )
    .expect_error(
      audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", format = "GRanges", quiet = TRUE),
      "format", "reject format='GRanges'"
    )
    .expect_error(
      audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", type = "normal",
                                  svalue = TRUE, quiet = TRUE),
      "svalue", "reject normal+svalue"
    )
    bad_res <- results(d, name = "Intercept")
    .expect_error(
      audit_lfcShrink_consistency(d, coef = "condition_B_vs_A", res = bad_res, quiet = TRUE),
      "does not match", "reject mismatched res coef"
    )
    message("  PASS: all 13 validation & scope guard errors behaved as expected.")

    message(sprintf("=== ALL 8 SELF-TEST SUITES PASSED (DESeq2 %s) ===", deseq2_ver))
  }
}
