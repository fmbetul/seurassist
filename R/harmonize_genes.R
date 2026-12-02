# Ensembl-ID-keyed gene-symbol harmonisation of Cell Ranger count matrices.
# Applied BEFORE a Seurat object is created. Ported from the 31-herb-multiome /
# 4-functional-bmi-gwas-perturbseq pipelines.
#
# Why at the count-matrix level, keyed on the Ensembl ID: Read10X()'s default
# make.unique() turns duplicate symbols into orphan "SYMBOL.1" rows that never
# match a marker list. Reading with gene.column = 1 (Ensembl) and collapsing by
# SUMMING counts replaces that silent mangling with a logged merge.

# Resolution tiers, in the order they are tried.
.HARMONIZE_TIERS <- c("orgdb_ensembl", "limma_alias", "cellranger_symbol",
                     "ensembl_id")

# Heavy annotation packages are Suggests; fail with a clear message.
.need_pkg <- function(pkg, why = NULL) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("package '", pkg, "' is required",
         if (!is.null(why)) paste0(" ", why), " but is not installed",
         call. = FALSE)
  invisible(TRUE)
}

#' Strip an Ensembl version suffix
#'
#' `ENSG00000123456.7` becomes `ENSG00000123456`. For lookups only: the
#' original ID stays the key, so stripping can never collapse two features.
#'
#' @param x Character vector of Ensembl IDs.
#' @return Character vector without version suffixes.
#' @examples
#' strip_ensembl_version(c("ENSG00000123456.7", "ENSG00000000003"))
#' @export
strip_ensembl_version <- function(x) sub("\\.[0-9]+$", "", x)

#' Read a Cell Ranger features table
#'
#' @param path A matrix directory containing `features.tsv[.gz]`, or the
#'   features file itself.
#' @param feature_type Feature type(s) to keep, or `NULL` for all (Cell Ranger
#'   writes "Gene Expression", "Peaks", "CRISPR Guide Capture", ...).
#' @return data.frame with `feature_id`, `feature_name`, `feature_type`.
#' @examples
#' d <- tempfile(); dir.create(d)
#' writeLines(c("ENSG1\tA\tGene Expression", "chr1:1-2\tchr1:1-2\tPeaks"),
#'            file.path(d, "features.tsv"))
#' read_cellranger_features(d)
#' @export
read_cellranger_features <- function(path, feature_type = "Gene Expression") {
  f <- if (dir.exists(path)) {
    hit <- list.files(path, pattern = "^features\\.tsv(\\.gz)?$",
                      full.names = TRUE)
    if (!length(hit)) stop("features.tsv[.gz] not found in: ", path,
                           call. = FALSE)
    hit[1]
  } else {
    if (!file.exists(path)) stop("features file not found: ", path,
                                 call. = FALSE)
    path
  }
  feat <- utils::read.delim(f, header = FALSE, stringsAsFactors = FALSE,
                            quote = "", colClasses = "character")
  if (ncol(feat) < 2)
    stop("features table has ", ncol(feat), " column(s); expected >= 2: ", f,
         call. = FALSE)
  names(feat)[1:2] <- c("feature_id", "feature_name")
  if (ncol(feat) >= 3) names(feat)[3] <- "feature_type" else
    feat$feature_type <- "Gene Expression"
  feat <- feat[, c("feature_id", "feature_name", "feature_type")]
  if (!is.null(feature_type)) {
    keep <- feat$feature_type %in% feature_type
    if (!any(keep))
      stop("No features of type '", paste(feature_type, collapse = "/"),
           "' in ", f, " (present: ",
           paste(unique(feat$feature_type), collapse = ", "), ")", call. = FALSE)
    feat <- feat[keep, , drop = FALSE]
  }
  rownames(feat) <- NULL
  feat
}

#' The pinned org.Hs.eg.db version, for provenance
#'
#' @return Version string.
#' @export
orgdb_version <- function() {
  .need_pkg("org.Hs.eg.db", "to record the gene-symbol map version")
  as.character(utils::packageVersion("org.Hs.eg.db"))
}

#' Build the Ensembl-ID-keyed symbol map for one Cell Ranger reference
#'
#' Resolver tiers (first hit wins): (1) `orgdb_ensembl`, a unique Ensembl ->
#' SYMBOL mapping in org.Hs.eg.db; (2) `limma_alias`, the Cell Ranger symbol
#' resolved by `limma::alias2SymbolTable`; (3) `cellranger_symbol`, as-is;
#' (4) `ensembl_id`, no symbol at all.
#'
#' @param ensembl_ids Unique Ensembl gene IDs (the `feature_id` column).
#' @param symbols_cellranger Matching Cell Ranger symbols.
#' @param species Passed to `limma::alias2SymbolTable` (`"Hs"`).
#' @return data.frame, one row per input feature: `ensembl_gene_id`,
#'   `ensembl_lookup`, `symbol_cellranger`, `symbol_orgdb`, `symbol_limma`,
#'   `symbol_approved`, `resolution_tier` (factor), `orgdb_n_matches`.
#' @seealso [harmonize_counts_by_ensembl()], [read_harmonized_counts()]
#' @export
build_ensembl_symbol_map <- function(ensembl_ids, symbols_cellranger,
                                     species = "Hs") {
  .need_pkg("org.Hs.eg.db"); .need_pkg("AnnotationDbi"); .need_pkg("limma")
  if (length(ensembl_ids) != length(symbols_cellranger))
    stop("`ensembl_ids` and `symbols_cellranger` must have the same length",
         call. = FALSE)
  if (anyDuplicated(ensembl_ids))
    stop("duplicated Ensembl gene ID(s) in the feature table; the ID must be ",
         "unique for keying to be safe. First: ",
         paste(utils::head(unique(ensembl_ids[duplicated(ensembl_ids)]), 5),
               collapse = ", "), call. = FALSE)

  lookup <- strip_ensembl_version(ensembl_ids)

  hits <- suppressMessages(suppressWarnings(
    AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = unique(lookup),
                          keytype = "ENSEMBL", column = "SYMBOL",
                          multiVals = "list")))
  n_match  <- vapply(hits, function(v) sum(!is.na(v)), integer(1))
  uniq_sym <- vapply(hits, function(v) {
    v <- unique(v[!is.na(v)]); if (length(v) == 1L) v else NA_character_
  }, character(1))
  symbol_orgdb    <- unname(uniq_sym[lookup])
  orgdb_n_matches <- unname(n_match[lookup])
  orgdb_n_matches[is.na(orgdb_n_matches)] <- 0L

  cr <- symbols_cellranger; cr[is.na(cr)] <- ""
  has_cr <- nzchar(cr)
  symbol_limma <- rep(NA_character_, length(cr))
  if (any(has_cr)) {
    res <- suppressMessages(suppressWarnings(
      limma::alias2SymbolTable(cr[has_cr], species = species)))
    res[!nzchar(res)] <- NA_character_
    symbol_limma[has_cr] <- res
  }

  approved <- rep(NA_character_, length(ensembl_ids))
  tier     <- rep(NA_character_, length(ensembl_ids))
  take <- function(sel, sym, nm) { approved[sel] <<- sym[sel]; tier[sel] <<- nm }
  take(!is.na(symbol_orgdb) & nzchar(symbol_orgdb), symbol_orgdb, "orgdb_ensembl")
  take(is.na(tier) & !is.na(symbol_limma) & nzchar(symbol_limma), symbol_limma,
       "limma_alias")
  take(is.na(tier) & has_cr, cr, "cellranger_symbol")
  take(is.na(tier), ensembl_ids, "ensembl_id")

  data.frame(ensembl_gene_id = ensembl_ids, ensembl_lookup = lookup,
             symbol_cellranger = symbols_cellranger, symbol_orgdb = symbol_orgdb,
             symbol_limma = symbol_limma, symbol_approved = approved,
             resolution_tier = factor(tier, levels = .HARMONIZE_TIERS),
             orgdb_n_matches = as.integer(orgdb_n_matches),
             stringsAsFactors = FALSE)
}

#' Collapse an Ensembl-keyed count matrix onto approved symbols
#'
#' Rows that map to the same symbol are SUMMED (and logged), so no duplicate
#' row names survive.
#'
#' @param counts Sparse features x cells matrix with Ensembl IDs as row names.
#' @param map Output of [build_ensembl_symbol_map()] covering every row name.
#' @param sample_id Label for messages.
#' @return A list: `counts` (symbols x cells), `feature_meta` (per-symbol
#'   provenance), `merge_log` (symbols built from >1 ID), `unresolved`
#'   (features resolved only at tier `cellranger_symbol`/`ensembl_id`),
#'   `summary` (one-row data.frame) and `map`.
#' @examples
#' counts <- Matrix::Matrix(c(1,2,3,4,5,6), 3, 2, sparse = TRUE,
#'   dimnames = list(c("E1","E2","E3"), c("c1","c2")))
#' map <- data.frame(ensembl_gene_id = c("E1","E2","E3"),
#'   symbol_cellranger = c("A","A","B"), symbol_approved = c("A","A","B"),
#'   resolution_tier = factor("orgdb_ensembl"))
#' harmonize_counts_by_ensembl(counts, map)$counts
#' @export
harmonize_counts_by_ensembl <- function(counts, map, sample_id = NA_character_) {
  if (is.null(rownames(counts)))
    stop("counts must have Ensembl ID row names (Read10X(gene.column = 1))",
         call. = FALSE)
  miss <- setdiff(rownames(counts), map$ensembl_gene_id)
  if (length(miss))
    stop(length(miss), " count-matrix row name(s) absent from the symbol map. ",
         "First: ", paste(utils::head(miss, 5), collapse = ", "),
         "\nThe map must be built from the SAME features.tsv as the matrix.",
         call. = FALSE)

  m   <- map[match(rownames(counts), map$ensembl_gene_id), , drop = FALSE]
  grp <- factor(m$symbol_approved)

  collapsed <- methods::as(Matrix::fac2sparse(grp) %*% counts, "CsparseMatrix")
  rownames(collapsed) <- levels(grp)
  colnames(collapsed) <- colnames(counts)

  ids  <- split(m$ensembl_gene_id, grp)
  fm <- data.frame(
    symbol             = levels(grp),
    n_ensembl_ids      = lengths(ids, use.names = FALSE),
    ensembl_gene_ids   = vapply(ids, paste, "", collapse = ";"),
    symbols_cellranger = vapply(split(m$symbol_cellranger, grp),
                                function(x) paste(unique(x), collapse = ";"), ""),
    resolution_tiers   = vapply(split(as.character(m$resolution_tier), grp),
                                function(x) paste(sort(unique(x)), collapse = ";"), ""),
    stringsAsFactors = FALSE)
  rownames(fm) <- fm$symbol

  merge_log <- fm[fm$n_ensembl_ids > 1L, , drop = FALSE]
  merge_log <- merge_log[order(-merge_log$n_ensembl_ids, merge_log$symbol), ,
                         drop = FALSE]
  unresolved <- m[m$resolution_tier %in% c("cellranger_symbol", "ensembl_id"),
                  c("ensembl_gene_id", "symbol_cellranger", "symbol_approved",
                    "resolution_tier"), drop = FALSE]

  tt <- table(factor(as.character(m$resolution_tier), levels = .HARMONIZE_TIERS))
  summ <- data.frame(
    sample_id = sample_id, n_features_before = nrow(counts),
    n_features_after = nrow(collapsed), n_symbols_merged = nrow(merge_log),
    n_features_merged_away = nrow(counts) - nrow(collapsed),
    n_renamed_vs_cellranger = sum(m$symbol_cellranger != m$symbol_approved,
                                  na.rm = TRUE),
    stringsAsFactors = FALSE)
  for (tv in .HARMONIZE_TIERS) summ[[paste0("n_tier_", tv)]] <- as.integer(tt[[tv]])

  message(sprintf("  harmonise %s: %d Ensembl features -> %d symbols (%d summed from >1 ID)",
                  sample_id, nrow(counts), nrow(collapsed), nrow(merge_log)))
  list(counts = collapsed, feature_meta = fm, merge_log = merge_log,
       unresolved = unresolved, summary = summ, map = m)
}

#' Read a Cell Ranger matrix directory and return harmonised RNA counts
#'
#' Reads with `Read10X(gene.column = 1)` (Ensembl IDs), builds the symbol map
#' from the same `features.tsv`, and collapses onto approved symbols. Non-RNA
#' feature types (e.g. ATAC peaks in an ARC matrix) are returned untouched.
#'
#' @param matrix_dir `filtered_feature_bc_matrix` (or `raw_`) directory.
#' @param sample_id Label for messages and log file names.
#' @param log_dir If given, [write_harmonization_logs()] writes the audit
#'   files there.
#' @return A list: `rna` (symbols x cells), `other` (named list of other
#'   feature-type matrices), `harmonization` (see
#'   [harmonize_counts_by_ensembl()]) and `map`.
#' @export
read_harmonized_counts <- function(matrix_dir, sample_id = basename(matrix_dir),
                                   log_dir = NULL) {
  raw  <- Seurat::Read10X(data.dir = matrix_dir, gene.column = 1)
  mats <- if (is.list(raw)) raw else list(`Gene Expression` = raw)
  if (!"Gene Expression" %in% names(mats))
    stop("no 'Gene Expression' matrix in ", matrix_dir, " (found: ",
         paste(names(mats), collapse = ", "), ")", call. = FALSE)
  feat <- read_cellranger_features(matrix_dir, feature_type = "Gene Expression")
  map  <- build_ensembl_symbol_map(feat$feature_id, feat$feature_name)
  harm <- harmonize_counts_by_ensembl(mats[["Gene Expression"]], map,
                                      sample_id = sample_id)
  if (!is.null(log_dir)) write_harmonization_logs(harm, log_dir, sample_id)
  list(rna = harm$counts, other = mats[setdiff(names(mats), "Gene Expression")],
       harmonization = harm, map = map)
}

#' Write the harmonisation audit files for one sample
#'
#' Writes `<sample>_symbol_map.csv`, `_symbol_merges.csv`,
#' `_symbol_unresolved.csv` and `_symbol_summary.csv`, so every merge and every
#' unmapped gene is on record.
#'
#' @param harm The `harmonization` element of [read_harmonized_counts()].
#' @param log_dir Output directory (created if needed).
#' @param sample_id Label for the file names.
#' @return `log_dir`, invisibly.
#' @export
write_harmonization_logs <- function(harm, log_dir, sample_id) {
  dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
  p <- function(s) file.path(log_dir, paste0(sample_id, "_", s))
  utils::write.csv(harm$map,        p("symbol_map.csv"),        row.names = FALSE)
  utils::write.csv(harm$merge_log,  p("symbol_merges.csv"),     row.names = FALSE)
  utils::write.csv(harm$unresolved, p("symbol_unresolved.csv"), row.names = FALSE)
  utils::write.csv(harm$summary,    p("symbol_summary.csv"),    row.names = FALSE)
  invisible(log_dir)
}
