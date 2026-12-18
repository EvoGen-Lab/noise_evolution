###############################################################
### functions_external.R
### Functions for the comparison with published noise data
### (Section 9), sourced by external_validation.R after
### functions.R, whose fit_counts_offset() fits each count-matrix
### source.
###
### Validation of the MIX.SC NB fit (mean, CV^2, dispersion, burst size)
### against published yeast noise data. Summary-statistic sources (Newman, Keren,
### Stewart-Ornstein) enter through add_burst_terms(); count-matrix sources
### (Gasch, Nadal-Ribelles, Jackson, Jariani) are read, QC'd, mapped to ORFs and
### fitted with the same offset NB model. All sources then share one
### (ORF, Mean, CV2, Fano, DISP, BSIZE) layout, so cor_row() compares any pair.
###
### Outline (function name - purpose):
###     cor_row() - Spearman rank correlation between two vectors, with pairwise-complete filtering; returns one row (n, rho, p).
###     add_burst_terms() - Implied Fano factor (Fano_implied), burst size, and dispersion algebraically recovered from a reported mean and CV^2; count scale, or relative units where only rank statistics on burst size apply.
###     read_header_line() - Header line of a delimited file as a character vector, with quotes stripped.
###     get_data_header() - Sample/gene names of a file's header with the row-id field removed, whichever header convention the file uses.
###     fread_matrix() - Fast row-named numeric matrix reader (fread based) with column selection.
###     to_numeric_matrix() - Coerces a table to a numeric matrix, reporting and dropping non-numeric columns.
###     map_to_orf() - Resolves gene identifiers to systematic ORF names (NA when unresolved).
###     fit_scrna_source() - One published scRNA-seq source: ORF collapse, cell/gene QC and offset NB fit, returned on the NB.SC layout (ORF, Mean, CV2, Fano, DISP, BSIZE).
###     mean_adjusted_noise() - Loess residual of log CV^2 on log mean: noise relative to genes of similar abundance.
###     noise_corr_rows() - Spearman correlation of mean, CV2, dispersion and burst size between a source and MIX.SC or between two sources.
###     adj_corr_row() - agreement of a source's mean-adjusted noise (CV2_ADJ) with MIX.SC's over the genes both report.
###############################################################

## Spearman rank correlation between two vectors on their pairwise-finite
## observations; returns a one-row data.frame (n, rho, p). Rank correlation
## suits the external validation because both the NB-fitted and the external
## abundance and noise statistics are heavy-tailed, and it makes no
## assumption about the shape of that tail. Needs at least 3 finite pairs.
cor_row <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  # exact = FALSE selects the asymptotic t approximation for the Spearman
  # p-value, which remains valid when the ranks contain ties.
  if (sum(keep) < 3) return(data.frame(n = sum(keep), rho = NA_real_, p = NA_real_))
  ct <- suppressWarnings(cor.test(x[keep], y[keep], method = "spearman", exact = FALSE))
  data.frame(n = sum(keep), rho = unname(ct$estimate), p = ct$p.value)
}

## Implied Fano factor, burst size, and dispersion recovered from a
## reported mean and CV^2, for a data frame with columns Mean and CV2. The NB
## identity used for MIX.SC runs in reverse: Fano = mean * CV^2, burst size =
## Fano - 1, dispersion = (Fano - 1) / mean (burst size / mean). This is an algebraic
## transform of the reported summary statistics, not a re-fit. The implied Fano
## factor goes in Fano_implied; a Fano column the source carries is left as it was.
## Burst size and frequency are mRNA-level kinetic constructs while the
## protein-level sources add translational and degradation noise.
## scale = "count" (counts or molecules): Fano <= 1 (sub-Poissonian) is read as
## measurement noise and gives NA burst terms.
## scale = "relative" (arbitrary-unit fluorescence): mean * CV^2 carries the
## instrument's gain c, so Fano > 1 gating, Fano - 1 and (Fano - 1) / mean are not
## unit-free (the last is not even rank-invariant to c). DISP is NA, and BSIZE holds the
## implied Fano factor itself, which ranks the genes exactly as Fano - 1 does, so only
## rank statistics (Spearman) on BSIZE are meaningful. CV^2 and the mean-adjusted noise
## are the unit-free comparisons for these sources.
add_burst_terms <- function(d, scale = c("count", "relative")) {
  scale <- match.arg(scale)
  stopifnot(all(c("Mean", "CV2") %in% names(d)))
  fano <- d$Mean * d$CV2
  d$Fano_implied <- fano
  if (scale == "relative") {
    d$BSIZE <- fano
    d$DISP <- NA_real_
  } else {
    ok <- fano > 1
    d$BSIZE <- ifelse(ok, fano - 1, NA_real_)
    d$DISP <- ifelse(ok, (fano - 1) / d$Mean, NA_real_)
  }
  d
}

## read_header_line() parses only the header line of a delimited file, so the
## header's own field count is known independently of fread()'s header
## detection. The scRNA-seq sources write the header one field short of the
## data rows (the row-id column is unnamed), a layout fread() cannot
## reconcile on its own. Surrounding quotes are stripped from each field.
read_header_line <- function(path, sep = "\t", skip = 0) {
  stopifnot(is.character(path), length(path) == 1, file.exists(path), is.numeric(skip), length(skip) == 1, skip >= 0)
  lines  <- readLines(path, n = skip + 1)
  if (length(lines) < skip + 1) stop("read_header_line(): ", path, " has only ", length(lines), " line(s), fewer than the header at line ", skip + 1)
  fields <- strsplit(lines[skip + 1], sep, fixed = TRUE)[[1]]
  gsub('^"|"$', "", fields)
}

## get_data_header() returns the sample/gene names of a file's header with the
## row-id field removed. Two header conventions occur in the scRNA-seq
## sources: the header omits the row-id field (Jackson), so it is one field
## shorter than a data row; or it labels the field, explicitly (Gasch) or with
## a blank (Jariani), so header and data rows have equal length. Comparing the
## header's field count with the first data row's tells them apart, so
## fread_matrix() always receives names for the data columns only.
get_data_header <- function(path, sep = "\t", skip = 0) {
  header.raw <- read_header_line(path, sep = sep, skip = skip)
  lines      <- readLines(path, n = skip + 2)
  if (length(lines) < skip + 2) stop("get_data_header(): ", path, " has a header but no data row")
  n.data     <- length(strsplit(lines[skip + 2], sep, fixed = TRUE)[[1]])
  if (length(header.raw) == n.data - 1) {
    header.raw            # header already omits the row-id field
  } else if (length(header.raw) == n.data) {
    header.raw[-1]         # header carries a label (or blank) for the row-id field; drop it
  } else {
    stop("get_data_header(): header has ", length(header.raw),
         " field(s) but the first data row has ", n.data,
         " field(s) in ", path, "; this file matches neither the ",
         "'header omits row-id' nor the 'header labels row-id' convention")
  }
}

## fread_matrix() is a fast equivalent of as.matrix(read.delim(path, row.names
## = 1)) built on data.table::fread(). keep is a logical vector over
## get_data_header()'s columns selecting which to parse (NULL keeps all), so
## only the columns a source needs are read. Data rows are read with header =
## FALSE; each row's first field becomes the row name and column names come
## from get_data_header(), which makes the +1 column shift below correct for
## every source.
fread_matrix <- function(path, keep = NULL, sep = "\t", skip = 0, ...) {
  header <- get_data_header(path, sep = sep, skip = skip)
  if (is.null(keep)) keep <- rep(TRUE, length(header))
  col.idx <- c(1L, which(keep) + 1L)   # +1 shifts past the row-id field, which the header never names
  dt  <- fread(file = path, sep = sep, skip = skip + 1, header = FALSE, select = col.idx, ...)
  mat <- as.matrix(dt[, -1, with = FALSE])
  colnames(mat) <- header[keep]
  rownames(mat) <- dt[[1]]
  mat
}

## to_numeric_matrix() coerces a table to a numeric matrix. One non-numeric
## column (a metadata field, a stray total-count column, a blank trailing
## column) would otherwise turn the whole as.matrix() result into character.
## Columns that do not convert cleanly are reported by name and dropped, so
## rowsum() and the NB fit receive numeric input.
to_numeric_matrix <- function(df, label) {
  mat <- as.matrix(df)
  if (is.character(mat)) {
    ## as.numeric() on the whole matrix keeps the matrix shape, also for one row or one column
    num <- matrix(suppressWarnings(as.numeric(mat)), nrow(mat), ncol(mat), dimnames = dimnames(mat))
    # a column is genuinely non-numeric if it produced an NA somewhere
    # that was not already a blank entry in the original character data
    bad <- colSums(is.na(num) & mat != "", na.rm = TRUE) > 0
    if (any(bad))
      message(label, ": dropping ", sum(bad), " non-numeric column(s): ",
              paste(head(colnames(mat)[bad], 10), collapse = ", "))
    mat <- num[, !bad, drop = FALSE]
    rownames(mat) <- rownames(df)
    if (ncol(mat) == 0) stop(label, ": no numeric columns remain after dropping non-numeric ones")
  }
  storage.mode(mat) <- "numeric"
  mat
}

## map_to_orf() returns the systematic ORF name for each identifier in ids.
## Identifiers that match ORF.PATTERN are returned as given except for the
## suffix separator: the pattern accepts '-' or '.' before the dubious-ORF
## suffix (YAL047C-A / YAL047C.A), since the Jackson file writes it with a
## period, and the result always uses the hyphen that NB.SC and org.Sc.sgd.db
## use, so these genes merge. All other identifiers are
## looked up as common names in org.Sc.sgd.db. Identifiers that do not resolve
## (SUTs, CUTs, snoRNAs, ERCC spike-ins, names absent from SGD) return NA and
## are dropped by the caller. When no identifier at all matches as a common
## name, a message with a sample of them is printed and all are returned as NA;
## any other lookup error (for example org.Sc.sgd.db not installed) stops.
ORF.PATTERN <- "^Y[A-P][LR][0-9]{3}[CW]([.-][A-Z])?$"
map_to_orf <- function(ids, label = "") {
  is.orf <- grepl(ORF.PATTERN, ids)
  out <- ids
  need <- unique(ids[!is.orf])
  if (length(need) > 0) {
    # Common names are looked up in org.Sc.sgd.db. mapIds() returns NA for a key it does not know and
    # stops with "None of the keys entered are valid keys" when it knows none of them; that case means
    # the identifiers are not common names (often a systematic-name format the pattern above does not
    # cover), so it gives NA for all of them with a sample printed to diagnose the format. Any other
    # error (for example a missing annotation package) stops the script.
    looked.up <- tryCatch(
      suppressMessages(AnnotationDbi::mapIds(org.Sc.sgd.db::org.Sc.sgd.db, keys = need, keytype = "GENENAME",
                                             column = "ORF", multiVals = "first")),
      error = function(e) {
        if (!grepl("valid keys", conditionMessage(e))) stop(e)
        message(label, ": ", length(need), " identifier(s) did not match the systematic-ORF ",
                "pattern and also failed as GENENAME lookups. Sample: ",
                paste(head(need, 10), collapse = ", "))
        setNames(rep(NA_character_, length(need)), need)
      })
    out[!is.orf] <- unname(looked.up[match(ids[!is.orf], need)])
  }
  ## One spelling of the dubious-ORF suffix (YAL047C-A), the form NB.SC and org.Sc.sgd.db use
  out <- sub("\\.(?=[A-Z]$)", "-", out, perl = TRUE)
  stopifnot(!any(grepl("\\.[A-Z]$", out)))
  n.unresolved <- sum(is.na(out))
  if (n.unresolved > 0)
    message(label, ": ", n.unresolved, " of ", length(out), " row(s) did not resolve to an ORF and will be dropped")
  out
}

## fit_scrna_source: takes the raw genes-by-cells count matrix of one published single-cell source to a
## data.frame keyed by ORF, with the Mean/CV2/Fano/DISP/BSIZE content NB.SC carries, so every source
## merges against NB.SC the same way.
##   1. Row names raw_ids resolve to systematic ORFs (map_to_orf); rows that never map are dropped and rows
##      sharing an ORF are summed (TSS- or isoform-level rows collapse to one gene-level row).
##   2. QC drops cells whose library size is below min_cell_count, then genes detected in fewer than
##      min_cells_expr of the remaining cells. The thresholds are arguments because the sources differ
##      widely in depth and cell number.
##   3. Exposure is each cell's library size divided by the source's mean library size, so MU is in
##      counts per cell of mean library size and CV2 = 1/MU + DISP is at this dataset's own depth. MIX.SC
##      is offset by the median library over all cells of this study, so the two MU scales differ by a
##      constant factor per source, which leaves the Spearman correlations of MU unchanged. DISP is phi and
##      BSIZE = MU*DISP, the definitions documented for NB.SC.
## cl is optional and passed to fit_counts_offset(): NULL fits on one core; a PSOCK cluster from
## parallel::makeCluster() splits genes across workers (the driver reuses one cluster for all sources).
fit_scrna_source <- function(mat, raw_ids, label, min_cell_count, min_cells_expr, cl = NULL) {
  stopifnot(is.numeric(min_cell_count), length(min_cell_count) == 1, min_cell_count >= 0,
            is.numeric(min_cells_expr), length(min_cells_expr) == 1, min_cells_expr >= 0)
  orf <- map_to_orf(raw_ids, label)
  mat <- mat[!is.na(orf), , drop = FALSE]
  orf <- orf[!is.na(orf)]
  mat <- rowsum(mat, group = orf)

  mat <- mat[, colSums(mat) >= min_cell_count, drop = FALSE]
  mat <- mat[rowSums(mat > 0) >= min_cells_expr, , drop = FALSE]

  exposure <- colSums(mat) / mean(colSums(mat))
  fit <- fit_counts_offset(mat, exposure, cl = cl)
  data.frame(
    ORF   = rownames(fit),
    Mean  = fit$MU,
    CV2   = fit$CV^2,
    Fano  = fit$FANO,
    DISP  = fit$DISP,
    BSIZE = fit$BSIZE,
    stringsAsFactors = FALSE
  )
}

## mean_adjusted_noise() expresses each gene's noise relative to genes of
## similar abundance in the same dataset, the idea behind Newman et al.'s DM
## statistic: the residual of log CV^2 from a loess trend on log mean. The
## trend is fitted within each source, so each dataset keeps its own capture
## efficiency and units and the residual isolates gene-specific noise that can
## be compared across datasets. Genes with non-positive or non-finite mean or
## CV^2 return NA.
mean_adjusted_noise <- function(mean, cv2, span = 0.3) {
  stopifnot(is.numeric(mean), is.numeric(cv2), length(mean) == length(cv2),
            is.numeric(span), length(span) == 1, span > 0, span <= 1)
  lm_ <- log(mean)
  lc  <- log(cv2)
  ok  <- is.finite(lm_) & is.finite(lc)
  res <- rep(NA_real_, length(mean))
  ## loess needs enough genes to place a smooth trend; fewer than 10 usable genes give NA
  if (sum(ok) < 10) { warning("mean_adjusted_noise(): fewer than 10 genes with a positive finite mean and CV^2; returning NA"); return(res) }
  fit <- loess(lc[ok] ~ lm_[ok], span = span)   # smooth abundance trend, as in Newman's DM
  res[ok] <- lc[ok] - predict(fit)              # residual = noise beyond the expected level at that abundance
  res
}

## noise_corr_rows: Spearman correlation of the mean, CV2, dispersion and burst size between two noise
## tables, one row per statistic. kind "vs_mix": key is a source name and tables[[key]] is that source merged
## with NB.SC on ORF (columns MU/Mean, CV2.x/CV2.y, ...), compared against MIX.SC. kind "pairwise": key is a
## pair of source names and the two tables in tables are merged on ORF. The values enter on their own scale:
## a rank correlation is unchanged by any monotone transform, and genes at the dispersion boundary (DISP = 0,
## BSIZE = 0) keep their place at the bottom of the ranks. The first column names the source or the comparison.
noise_corr_rows <- function(key, tables, kind = c("vs_mix", "pairwise")) {
  kind <- match.arg(kind)
  stats <- c("mean", "CV2", "dispersion", "burst_size")
  if (kind == "vs_mix") {
    d <- tables[[key]]
    x <- c("MU", "CV2.x", "DISP.x", "BSIZE.x"); y <- c("Mean", "CV2.y", "DISP.y", "BSIZE.y")
  } else {
    d <- merge(tables[[key[1]]], tables[[key[2]]], by = "ORF")
    x <- paste0(c("Mean", "CV2", "DISP", "BSIZE"), ".x"); y <- paste0(c("Mean", "CV2", "DISP", "BSIZE"), ".y")
  }
  out <- do.call(rbind, unname(Map(cor_row, d[x], d[y])))
  if (kind == "vs_mix") out$source <- key else out$comparison <- paste(key[1], "vs", key[2])
  out$statistic <- stats
  out
}

## adj_corr_row: agreement of source src's mean-adjusted noise (CV2_ADJ, a residual on the log scale) with
## MIX.SC's (nb_sc) over the genes both report.
adj_corr_row <- function(src, all_raw, nb_sc) {
  d <- merge(nb_sc[, c("ORF", "CV2_ADJ")], all_raw[[src]][, c("ORF", "CV2_ADJ")], by = "ORF")
  out <- cor_row(d$CV2_ADJ.x, d$CV2_ADJ.y)
  out$source <- src
  out
}
