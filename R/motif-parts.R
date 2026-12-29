#' @rdname motif_dag
#' @export
motif_parts <- function(dag) {
  checkmate::assert_class(dag, "motif_dag")
  groups <- lapply(dag$nodes$motif, function(parent) {
    children <- dag$edges$child[dag$edges$parent == parent]
    .partition_occurrences(dag, parent, children)
  })
  list(
    parts = vctrs::vec_rbind(!!!lapply(groups, `[[`, "parts")),
    counts = do.call(cbind, lapply(groups, `[[`, "counts")),
    occurrences = vctrs::vec_rbind(!!!lapply(groups, `[[`, "occurrences"))
  )
}

.escape_part_id <- function(x) {
  x <- gsub("%", "%25", x, fixed = TRUE)
  x <- gsub(":", "%3A", x, fixed = TRUE)
  gsub("&", "%26", x, fixed = TRUE)
}

.partition_occurrences <- function(dag, parent, children) {
  hits <- dag$occurrences[[parent]]
  glycan <- rep.int(seq_along(hits), lengths(hits))
  nodes <- unname(do.call(c, unname(hits)))
  if (is.null(nodes)) {
    nodes <- list()
  }
  covers <- lapply(seq_along(glycan), function(i) {
    g <- glycan[i]
    children[vapply(
      children,
      function(child) {
        for (set in dag$occurrences[[child]][[g]]) {
          if (all(nodes[[i]] %in% set)) return(TRUE)
        }
        FALSE
      },
      logical(1)
    )]
  })

  # Own is explicit even when every occurrence belongs to a child.
  sets <- unique(c(list(character()), covers))
  keys <- vapply(
    sets,
    function(set) {
      if (!length(set)) {
        return("own")
      }
      paste0("in:", paste(.escape_part_id(set), collapse = "&"))
    },
    character(1)
  )
  ord <- order(keys, method = "radix")
  sets <- sets[ord]
  parts <- tibble::tibble(
    part_id = paste(.escape_part_id(parent), keys[ord], sep = ":"),
    parent = parent,
    context = vapply(
      sets,
      function(x) {
        if (length(x)) paste(x, collapse = " & ") else "own"
      },
      character(1)
    ),
    children = sets,
    own = lengths(sets) == 0L
  )
  part <- vctrs::vec_match(covers, sets)
  n <- length(hits)
  counts <- matrix(
    tabulate(glycan + n * (part - 1L), n * nrow(parts)),
    nrow = n,
    dimnames = list(rownames(dag$counts), parts$part_id)
  )
  stopifnot(all(rowSums(counts) == dag$counts[, parent]))
  occurrences <- tibble::tibble(
    glycan_index = glycan,
    nodes = nodes,
    parent = parent,
    part_id = parts$part_id[part]
  )
  list(parts = parts, counts = counts, occurrences = occurrences)
}
