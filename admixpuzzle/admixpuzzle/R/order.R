#' Order ADMIXTURE components for plotting
#'
#' Think of analyzed samples as pieces of a jigsaw puzzle and solve it the
#' way you would solve a puzzle: start with an edge piece, keep adding the
#' piece that fits best, and leave the background (the sky) for last.
#'
#' 1. **Background**: the component present at a substantial level in the
#'    most samples.
#'    - Find the most admixed sample: the one whose main (largest)
#'      component is the smallest of all samples' main components.
#'    - That proportion is the *threshold*. Every sample has at least one
#'      component this large.
#'    - For each component, count the samples in which it reaches the
#'      threshold. The component with the highest count is the background.
#'      It is left out of the ordering (leaving k-1 components) and not used to group samples.
#' 2. **First**: the component with the most samples above 0.8, i.e. the
#'      most homogeneous group. Samples with **first** as their last proportions are placed in the first group.
#' 3. **Next**: Find the next component, which is the component shared by most samples in the first group. 
#'      Continue until you run out of K-1 components.
#'
#' @param Q Numeric matrix (samples x components) with column names.
#' @return A list with `order` (component names, left to right, background
#'   excluded) and `background` (the background component's name).
#' @export
order_components <- function(Q) {
  Q <- as.matrix(Q)
  comps <- colnames(Q)
  if (length(comps) == 1) return(list(order = comps, background = NA_character_))

  # 1. threshold: the main component of the most admixed sample
  min_prop <- min(apply(Q, 1, max))

  # 1. background: component reaching the threshold in the most samples
  background <- comps[which.min(colSums(Q < min_prop))]
  remaining <- setdiff(comps, background)

  # 2. first: most samples with a proportion > 0.8
  counts <- colSums(Q[, remaining, drop = FALSE] > 0.8)
  current <- remaining[which.max(counts)]
  remaining <- setdiff(remaining, current)
  ord <- current

  # 3. next: shares the most ancestry with the current one
  while (length(remaining) > 1) {
    rows <- Q[, current] > min_prop
    shared <- colSums(Q[rows, remaining, drop = FALSE])
    current <- names(shared)[order(shared, decreasing = TRUE)][1]
    ord <- c(ord, current)
    remaining <- setdiff(remaining, current)
  }
  ord <- c(ord, remaining)

  list(order = ord, background = background)
}

#' Order samples for the ADMIXTURE bar plot
#'
#' Each sample is put in the bin of its largest component (the second
#' largest if the largest is the background). Bins follow the component
#' order; within bins samples alternate descending / ascending by that
#' component so neighboring bins blend, and the last bin is ascending.
#'
#' @param Q Numeric matrix (samples x components) with column names.
#' @param comp_order,background As returned by [order_components()].
#' @return Integer vector: row indices of `Q` in plotting order.
#' @export
order_samples <- function(Q, comp_order, background = NA_character_) {
  Q <- as.matrix(Q)
  comps <- colnames(Q)

  bin <- apply(Q, 1, function(x) {
    o <- comps[order(x, decreasing = TRUE)]
    if (!is.na(background) && o[1] == background && length(o) > 1) o[2] else o[1]
  })

  out <- integer(0)
  n_bins <- length(comp_order)
  for (i in seq_len(n_bins)) {
    comp <- comp_order[i]
    idx <- which(bin == comp)
    if (i == n_bins || i %% 2 == 0) {
      idx <- idx[order(Q[idx, comp])]          # ascending
    } else {
      idx <- rev(idx[order(Q[idx, comp])])     # descending
    }
    out <- c(out, idx)
  }
  out
}
