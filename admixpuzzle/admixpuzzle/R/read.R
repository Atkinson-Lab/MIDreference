#' Read ADMIXTURE output for one K
#'
#' @param q_file Path to the ADMIXTURE Q file for this K, e.g.
#'   `"data/allcohorts_random.6.Q"`.
#' @param k The number of ancestral components (K); must match the number
#'   of columns in `q_file`.
#' @param populations Path to a tab-separated file with a header line and
#'   three columns: FID, IID, population. Every sample in the `.fam` file
#'   must be listed; rows are matched on FID and IID.
#' @param fam Path to the PLINK `.fam` file whose sample order matches the
#'   Q file. Defaults to `<prefix>.fam`, where `<prefix>` is `q_file`
#'   without its `.<k>.Q` ending.
#'
#' @return An object of class `admix_data`: a list with `samples` (a data
#'   frame with `id`, `fid`, `iid`, `population`), `Q` (a numeric matrix,
#'   samples x components, columns `V1..Vk`) and `k`.
#' @export
read_admixture <- function(q_file, k, populations,
                           fam = default_fam(q_file)) {
  if (missing(populations)) stop("`populations` is required")
  if (!file.exists(q_file)) stop("Q file not found: ", q_file)
  if (!file.exists(fam)) stop(".fam file not found: ", fam)
  if (!file.exists(populations)) stop("Populations file not found: ", populations)

  Q <- as.matrix(utils::read.table(q_file, header = FALSE))
  colnames(Q) <- paste0("V", seq_len(ncol(Q)))
  rownames(Q) <- NULL
  if (ncol(Q) != k) {
    stop(sprintf("%s has %d columns but k = %d", q_file, ncol(Q), k))
  }

  famdf <- utils::read.table(fam, header = FALSE, comment.char = "",
                             quote = "", colClasses = "character")
  if (nrow(famdf) != nrow(Q)) {
    stop(sprintf("%s has %d samples but %s has %d rows",
                 fam, nrow(famdf), q_file, nrow(Q)))
  }
  fid <- famdf[[1]]
  iid <- famdf[[2]]

  pt <- utils::read.delim(populations, header = TRUE, comment.char = "",
                          quote = "", colClasses = "character")
  if (ncol(pt) < 3) stop(populations, " needs 3 columns: FID, IID, population")
  m <- match(paste(fid, iid, sep = "\r"), paste(pt[[1]], pt[[2]], sep = "\r"))
  if (anyNA(m)) {
    stop(sum(is.na(m)), " samples in ", fam, " are missing from ", populations,
         ", e.g. ", fid[is.na(m)][1], " ", iid[is.na(m)][1])
  }

  samples <- data.frame(
    id = paste(fid, iid, sep = "_"),
    fid = fid,
    iid = iid,
    population = pt[[3]][m],
    stringsAsFactors = FALSE
  )
  structure(list(samples = samples, Q = Q, k = k), class = "admix_data")
}

default_fam <- function(q_file) {
  paste0(sub("\\.[0-9]+\\.Q$", "", q_file), ".fam")
}

#' @export
print.admix_data <- function(x, ...) {
  cat(sprintf("ADMIXTURE data: %d samples, K = %d\n", nrow(x$Q), x$k))
  tab <- table(x$samples$population)
  cat("Populations:", paste(sprintf("%s (%d)", names(tab), tab), collapse = ", "),
      "\n")
  invisible(x)
}
