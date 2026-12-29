#' Order motifs by containment and partition their occurrences
#'
#' [motif_dag()] constructs a directed acyclic graph from the measured
#' structures alone. [motif_parts()] partitions every occurrence using its
#' immediate children. No abundances or sample annotations are needed.
#'
#' @inheritParams count_motifs
#' @param motifs Motif names, structure strings or parsed structures as in
#'   [count_motifs()], or a specification from [dynamic_motifs()],
#'   [branch_motifs()] or [db_motifs()].
#' @param dag A result of [motif_dag()].
#'
#' @details
#' An edge points from the general motif (parent) to the more specific motif
#' (child). The parent must match the child structure under strict matching,
#' including substituents, alditols and alignment. A terminal or core constraint
#' must also be guaranteed by the child's alignment. A whole parent requires
#' a whole child. Every measured carrier of the child must carry the parent.
#' The child may occur more often than its parent on a carrier.
#'
#' Unobserved motifs are isolated. Mutually matching, equivalent definitions
#' are peers. Motifs are ordered by ID (radix order) before transitive
#' reduction. Use unique names for stable labels. Otherwise the input strings
#' or resolved specification labels serve as IDs. Named copies of the same
#' structure can have different alignments.
#'
#' Glycans must have a fixed topology. Generic residues such as `Hex` and
#' `HexNAc` are supported when all motifs use generic residues. In this
#' case a `Hex` match makes no claim about which hexose is present.
#' Concrete glycans can also be queried with generic patterns.
#' For topology alone, set `ignore_linkages = TRUE` or use fully unlinked
#' patterns such as `Hex(??-?)HexNAc(??-`. Linkage-specific queries require
#' resolved internal linkages. An open reducing end is allowed when resolving
#' its anomer would not introduce a match. Missing structures, floating groups
#' and ambiguous substituent positions cause errors even in topology mode.
#' Branch specifications retain the artificial core for matching and omit
#' it from occurrence node sets.
#'
#' A context is the set of immediate children having at least one occurrence
#' containing **all** nodes of this parent occurrence on this glycan.
#' Multiple embeddings covering the same node set count once. A joint context
#' counts once even if several children cover it. The empty set is the own
#' part. Every motif, including leaves, has an own column (possibly all zero).
#' Other contexts are stored only when observed. Counting is specific to the
#' supplied vocabulary. Pairwise structural matching and graph storage can
#' grow quadratically with the number of observed motifs.
#'
#' @returns
#' `motif_dag()` returns a list of class `motif_dag`.
#' - `nodes` contains motif IDs, parsed definitions, alignment, degree masks
#'   and the number of carrying input rows.
#' - `edges` has columns `parent` and `child` for immediate containment.
#' - `counts` is a glycan-by-motif matrix. `occurrences` contains the
#'   corresponding unique node sets, indexed by motif then glycan.
#' - `glycans` and `ignore_linkages` record the input structures and settings.
#'   `mono_type` summarizes the input residues (concrete, generic or mixed).
#'   `topology_only` indicates that linkage and anomer constraints are absent.
#'
#' `motif_parts()` returns a list with `parts` (IDs, parent, context label,
#' child ID vectors and own indicator), `counts` (glycans by part) and
#' `occurrences` (one row per occurrence with the 1-based glycan index, node
#' set and part ID). Use the child vectors for programmatic access. Part IDs
#' escape delimiters and are independent of the input order.
#'
#' @references Zhao and Bojar, Carbohydrate Research, 110179.
#'   \doi{10.1016/j.carres.2026.110179}.
#' @examples
#' glycans <- c(
#'   "Gal(b1-4)GlcNAc",
#'   "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc"
#' )
#' motifs <- c(
#'   LacNAc = "Gal(b1-4)GlcNAc",
#'   sialyl = "Neu5Ac(a2-3)Gal(b1-4)GlcNAc",
#'   LewisX = "Gal(b1-4)[Fuc(a1-3)]GlcNAc"
#' )
#' dag <- motif_dag(glycans, motifs)
#' dag$edges
#' parts <- motif_parts(dag)
#' parts$occurrences
#' rowSums(parts$counts[, parts$parts$parent == "LacNAc", drop = FALSE])
#'
#' # Generic topology with two occurrences on different arms
#' g <- "NeuAc(??-?)Hex(??-?)HexNAc(??-?)[Hex(??-?)HexNAc(??-?)]Hex(??-"
#' m <- c(HN = "Hex(??-?)HexNAc(??-", SHN = "NeuAc(??-?)Hex(??-?)HexNAc(??-")
#' motif_parts(motif_dag(g, m, ignore_linkages = TRUE))$counts
#' @export
motif_dag <- function(
  glycans,
  motifs,
  ...,
  alignments = NULL,
  ignore_linkages = FALSE
) {
  rlang::check_dots_empty()
  valid_ignore_linkages_arg(ignore_linkages)
  x <- ensure_glycans_are_structures(glycans)
  resolution <- .check_dag_glycans(x)
  args <- prepare_motif_args(
    x,
    motifs,
    alignments,
    ignore_linkages,
    allow_duplicate_motifs = TRUE,
    warn_incompatible = FALSE
  )
  if (!length(args$motifs) || anyNA(args$motifs)) {
    cli::cli_abort("Supply at least one motif and no missing motifs.")
  }
  if (
    resolution$mono_type != "concrete" &&
      any(structure_mono_type(args$motifs) != "generic")
  ) {
    cli::cli_abort(c(
      "Glycans containing generic residues require generic motifs.",
      "i" = "Use generic patterns such as {.code Hex(??-?)HexNAc(??-}. Ignoring linkages does not determine residue identity."
    ))
  }
  topology_only <- ignore_linkages ||
    all(structure_level(args$motifs) == "topological")
  if (!topology_only && length(resolution$ambiguous_linkages)) {
    cli::cli_abort(c(
      "Resolve the ambiguous linkage in glycan rows {.val {resolution$ambiguous_linkages}}.",
      "i" = "For topology alone, set {.code ignore_linkages = TRUE} or use fully unlinked motifs."
    ))
  }
  ids <- if (is_motif_spec(motifs)) names(args$motifs) else names(motifs)
  if (is.null(ids)) {
    ids <- rep("", length(args$motifs))
  }
  missing <- is.na(ids) | !nzchar(ids)
  if (any(missing)) {
    ids[missing] <- as.character(motifs)[missing]
  }
  checkmate::assert_character(
    ids,
    any.missing = FALSE,
    min.chars = 1,
    unique = TRUE
  )
  ord <- order(ids, method = "radix")
  ids <- unname(ids[ord])
  args$motifs <- unname(args$motifs[ord])
  args$alignments <- unname(args$alignments[ord])
  if (!is.null(args$match_degree)) {
    args$match_degree <- unname(args$match_degree[ord])
  }
  args$motif_names <- ids
  args$glycan_names <- prepare_struc_names(glycans, x)

  # Resolve specifications once for both existing batch engines.
  counts <- do.call(count_motifs_, args)
  if (!topology_only && any(grepl("?", glyrepr::get_anomer(x), fixed = TRUE))) {
    possible <- args
    possible$mode <- "lenient"
    ambiguous <- which(rowSums(do.call(count_motifs_, possible) != counts) > 0L)
    if (length(ambiguous)) {
      cli::cli_abort(
        "Resolve the reducing-end anomer for glycan rows {.val {ambiguous}} before matching these motifs."
      )
    }
  }
  hits <- do.call(match_motifs_, args)
  if (inherits(motifs, "branch_motifs_spec")) {
    hits <- .trim_result_for_branch_motifs(hits)
  }
  hits <- lapply(hits, function(column) {
    lapply(column, function(sets) unique(lapply(sets, sort.int)))
  })
  if (!all(do.call(cbind, lapply(hits, lengths)) == counts)) {
    cli::cli_abort("Unique node sets disagree with motif counts.")
  }

  nodes <- tibble::tibble(
    motif = ids,
    motif_structure = args$motifs,
    alignment = args$alignments,
    match_degree = if (is.null(args$match_degree)) {
      rep(list(NULL), length(ids))
    } else {
      args$match_degree
    },
    n_carriers = as.integer(colSums(counts > 0L))
  )
  active <- which(nodes$n_carriers > 0L)
  edges <- .containment_edges(
    nodes[active, ],
    counts[, active, drop = FALSE] > 0L,
    ignore_linkages,
    !is.null(args$match_degree)
  )
  structure(
    list(
      nodes = nodes,
      edges = edges,
      counts = counts,
      occurrences = hits,
      glycans = x,
      mono_type = resolution$mono_type,
      topology_only = topology_only,
      ignore_linkages = ignore_linkages
    ),
    class = "motif_dag"
  )
}

.check_dag_glycans <- function(x) {
  if (!length(x) || anyNA(x)) {
    cli::cli_abort("Supply at least one glycan and no missing structures.")
  }
  if (has_any_floating_metadata(x)) {
    cli::cli_abort(
      "Localize floating parts and substituents before building a motif DAG."
    )
  }
  index <- index_unique_structures(x)
  types <- unique(vapply(index$graphs, graph_mono_type, character(1L)))
  if (!all(types %in% c("generic", "concrete", "mixed"))) {
    cli::cli_abort("Unknown residue identity in the input glycans.")
  }
  ambiguous_sub <- vapply(
    index$graphs,
    function(g) {
      any(grepl("[?/]", graph_vertex_attr(g, "sub")))
    },
    logical(1L)
  )
  if (any(ambiguous_sub)) {
    bad <- which(ambiguous_sub[index$restore])
    cli::cli_abort(
      "Resolve ambiguous substituent positions in glycan rows {.val {bad}}."
    )
  }
  ambiguous_link <- vapply(
    index$graphs,
    function(g) {
      any(grepl("[?/]", graph_linkages(g)))
    },
    logical(1L)
  )
  list(
    mono_type = if (length(types) == 1L) types[[1]] else "mixed",
    ambiguous_linkages = which(ambiguous_link[index$restore])
  )
}

.containment_edges <- function(nodes, carriers, ignore_linkages, branch) {
  ids <- nodes$motif
  if (length(ids) < 2L) {
    return(tibble::tibble(parent = character(), child = character()))
  }
  # Match each candidate parent against the child pattern itself, with
  # wildcards only on the query side. A free end is not a proven terminus.
  hits <- match_motifs_(
    nodes$motif_structure,
    nodes$motif_structure,
    nodes$alignment,
    ids,
    ids,
    ignore_linkages = ignore_linkages,
    match_degree = if (branch) nodes$match_degree else NULL
  )
  adjacency <- matrix(
    FALSE,
    length(ids),
    length(ids),
    dimnames = list(ids, ids)
  )
  for (p in seq_along(ids)) {
    candidates <- which(lengths(hits[[p]]) > 0L)
    if (nodes$alignment[p] != "substructure") {
      allowed <- nodes$alignment %in% c(nodes$alignment[p], "whole")
      candidates <- intersect(candidates, which(allowed))
    }
    for (child in setdiff(candidates, p)) {
      if (any(carriers[, child] & !carriers[, p])) {
        next
      }
      if (branch) {
        # Constrained branch nodes must land on constrained branch nodes,
        # never on the four unconstrained residues of the artificial core.
        contained <- vapply(
          hits[[p]][[child]],
          function(mapping) {
            all(nodes$match_degree[[child]][mapping[nodes$match_degree[[p]]]])
          },
          logical(1)
        )
        if (!any(contained)) next
      }
      adjacency[p, child] <- TRUE
    }
  }
  # Equivalent definitions cannot impose an arbitrary order on each other.
  adjacency <- adjacency & !t(adjacency)
  graph <- igraph::graph_from_adjacency_matrix(adjacency, mode = "directed")
  if (!igraph::is_dag(graph)) {
    cli::cli_abort("Cyclic motif containment.")
  }
  distance <- igraph::distances(graph, mode = "out")
  reachable <- is.finite(distance) & distance > 0
  for (p in seq_along(ids)) {
    children <- which(adjacency[p, ])
    if (length(children) > 1L) {
      indirect <- colSums(reachable[children, , drop = FALSE]) > 0
      adjacency[p, indirect] <- FALSE
    }
  }
  pairs <- which(t(adjacency), arr.ind = TRUE)
  tibble::tibble(parent = ids[pairs[, 2]], child = ids[pairs[, 1]])
}
