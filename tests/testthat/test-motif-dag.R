lac_example <- function() {
  p <- "Gal(b1-4)GlcNAc"
  s <- paste0("Neu5Ac(a2-3)", p)
  f <- "Gal(b1-4)[Fuc(a1-3)]GlcNAc"
  joint <- paste0("Neu5Ac(a2-3)", f)
  both <- paste0(
    s,
    "(b1-2)Man(a1-3)[",
    f,
    "(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc"
  )
  list(g = c(p, s, f, joint, both), m = c(P = p, S = s, F = f))
}

test_that("LacNAc atoms agree with glycowork 1.12.0 get_motif_atoms", {
  x <- lac_example()
  dag <- motif_dag(x$g, x$m)
  expect_equal(
    dag$edges,
    tibble::tibble(parent = c("P", "P"), child = c("F", "S"))
  )
  a <- motif_parts(dag)
  # Own, sialyl, fucosyl, both on one arm, then two distinct arms.
  expect_equal(
    unname(a$counts[, c("P:own", "P:in:S", "P:in:F", "P:in:F&S")]),
    rbind(diag(4), c(0, 1, 1, 0))
  )
  expect_identical(
    a$parts$children[[which(a$parts$part_id == "P:in:F&S")]],
    c("F", "S")
  )
  expect_equal(nrow(a$occurrences), sum(dag$counts))
  for (p in names(x$m)) {
    expect_equal(
      rowSums(a$counts[, a$parts$parent == p, drop = FALSE]),
      dag$counts[, p]
    )
  }
  expect_identical(dag$counts, count_motifs(x$g, x$m)[, dag$nodes$motif])
  expect_equal(motif_parts(motif_dag(x$g, rev(x$m))), a)
})

test_that("reduction keeps only immediate children and isolates incomparable motifs", {
  x <- lac_example()
  m <- c(x$m, J = x$g[4], absent = "Glc", Gal = "Gal")
  d <- motif_dag(x$g, m)
  expect_equal(d$edges, motif_dag(rev(x$g), rev(m))$edges)
  expect_equal(d$edges$child[d$edges$parent == "Gal"], "P")
  expect_equal(d$edges$parent[d$edges$child == "J"], c("F", "S"))
  expect_false("absent" %in% unlist(d$edges))
  expect_true(igraph::is_dag(igraph::graph_from_data_frame(d$edges)))
  expect_equal(motif_parts(d)$counts[4, "P:in:F&S"], 1L)
  separate <- motif_dag(x$g[4], c(F = "Fuc", S = "Neu5Ac"))
  expect_equal(nrow(separate$edges), 0)
  expect_equal(nrow(motif_parts(separate)$parts), 2)
  expect_equal(nrow(motif_parts(motif_dag("Gal", c(X = "Glc")))$occurrences), 0)
})

test_that("linkage direction, alignment and carrier inclusion constrain edges", {
  g <- c("Gal(b1-3)GlcNAc(b1-", "Gal(b1-4)GlcNAc(b1-")
  m <- c(
    general = "Gal(b1-?)GlcNAc",
    specific = g[1],
    other = g[2],
    wrong = "Gal(a1-3)GlcNAc"
  )
  d <- motif_dag(g, m)
  expect_equal(d$edges$child, c("other", "specific"))
  expect_true(all(d$edges$parent == "general"))
  expect_equal(nrow(motif_dag(g, m, ignore_linkages = TRUE)$edges), 0)
  # The same carriers do not force a free end to be terminal or core.
  m <- c(A = "Gal", B = "Gal(b1-4)GlcNAc")
  expect_equal(
    nrow(motif_dag(g[2], m, alignments = c("terminal", "substructure"))$edges),
    0
  )
  expect_equal(
    nrow(motif_dag(g[2], m, alignments = c("terminal", "whole"))$edges),
    1
  )
  expect_equal(nrow(motif_dag(g[2], m, alignments = "core")$edges), 0)
  expect_equal(
    nrow(motif_dag(g[2], c(A = "GlcNAc", B = g[2]), alignments = "core")$edges),
    1
  )
  same <- c(A = g[2], B = g[2], C = g[2], D = g[2])
  d <- motif_dag(
    g[2],
    same,
    alignments = c("substructure", "core", "terminal", "whole")
  )
  expect_equal(
    d$edges,
    tibble::tibble(
      parent = c("A", "A", "B", "C"),
      child = c("B", "C", "D", "D")
    )
  )
  rejected <- .containment_edges(
    d$nodes[1:2, ],
    matrix(c(TRUE, FALSE, TRUE, TRUE), 2),
    FALSE,
    FALSE
  )
  expect_equal(nrow(rejected), 0)
})

test_that("multiple embeddings and multiple children cannot inflate a parent", {
  g <- "GlcNAc(b1-2)[GlcNAc(b1-4)]Man(a1-"
  m <- c(P = "Man", C = "GlcNAc(b1-?)Man", D = "GlcNAc(b1-?)[GlcNAc(b1-?)]Man")
  d <- motif_dag(g, m)
  expect_equal(unname(d$counts[1, names(m)]), c(1L, 2L, 1L))
  expect_equal(
    unname(motif_parts(d)$counts[1, c("P:in:C", "C:in:D", "D:own")]),
    c(1L, 2L, 1L)
  )
  names(m) <- c("A:B", "A&B", "own")
  expect_false(anyDuplicated(motif_parts(motif_dag(g, m))$parts$part_id) > 0)
  expect_error(motif_dag(g, c(x = "Gal", x = "Man")))
})

test_that("resolved specifications preserve counts and branch suffix rules", {
  g <- paste0(lac_example()$g[5], "(b1-")
  for (spec in list(dynamic_motifs(2), branch_motifs())) {
    d <- motif_dag(g, spec)
    counts <- count_motifs(g, spec)
    expect_equal(d$counts, counts[, d$nodes$motif, drop = FALSE])
    expect_equal(sum(motif_parts(d)$counts), sum(counts))
    if (inherits(spec, "branch_motifs_spec")) {
      for (i in seq_along(d$occurrences)) {
        expect_true(all(
          lengths(d$occurrences[[i]][[1]]) == sum(d$nodes$match_degree[[i]])
        ))
      }
    }
  }
})

test_that("unresolved structures fail explicitly before occurrence matching", {
  expect_error(motif_dag(c("Gal", NA_character_), "Gal"), "missing")
  expect_error(motif_dag("{6S}Gal(a1-3)Glc(a1-", "Gal"), "floating")
  expect_error(motif_dag("{Gal(b1-4)}Gal(b1-3)GlcNAc(b1-", "Gal"), "floating")
  expect_error(motif_dag("Hex(b1-4)GlcNAc", "Gal"), "generic motifs")
  expect_error(motif_dag("Gal(b1-3/4)GlcNAc", "Gal"), "ambiguous linkage")
  expect_error(motif_dag("Gal", "Gal(a1-"), "reducing-end")
  expect_equal(motif_dag("Gal", "Gal")$counts[1, 1], 1)
})

test_that("generic topologies split occurrences without imputing linkages", {
  m <- c(
    P = "Hex(??-?)HexNAc(??-",
    S = "NeuAc(??-?)Hex(??-?)HexNAc(??-",
    F = "Hex(??-?)[dHex(??-?)]HexNAc(??-"
  )
  g <- c(
    unname(m),
    "NeuAc(??-?)Hex(??-?)[dHex(??-?)]HexNAc(??-",
    paste0(m["S"], "?)", "[", m["F"], "?)]Hex(??-")
  )
  dag <- motif_dag(g, m, ignore_linkages = TRUE)
  expect_equal(dag$mono_type, "generic")
  expect_true(dag$topology_only)
  expect_equal(
    dag$edges,
    tibble::tibble(parent = c("P", "P"), child = c("F", "S"))
  )
  expect_equal(
    dag$counts,
    count_motifs(g, m, ignore_linkages = TRUE)[, dag$nodes$motif]
  )
  expect_equal(motif_parts(dag), motif_parts(motif_dag(g, rev(m))))
  parts <- motif_parts(dag)
  expect_equal(
    unname(parts$counts[, c("P:own", "P:in:S", "P:in:F", "P:in:F&S")]),
    rbind(diag(4), c(0, 1, 1, 0))
  )
  expect_equal(
    rowSums(parts$counts[, parts$parts$parent == "P"]),
    dag$counts[, "P"]
  )
  d <- motif_dag(
    g,
    m,
    alignments = c("terminal", "substructure", "terminal"),
    ignore_linkages = TRUE
  )
  expect_equal(d$edges$child, "F")
})

test_that("ignoring linkage never invents a concrete identity or a localization", {
  g <- "Hex(??-?)HexNAc(??-"
  expect_error(
    motif_dag(g, "Gal(b1-4)GlcNAc", ignore_linkages = TRUE),
    "generic motifs"
  )
  expect_error(
    motif_dag(g, c("Hex(??-", "Gal(??-?)HexNAc(??-"), ignore_linkages = TRUE),
    "generic motifs"
  )
  expect_error(motif_dag(g, "Hex(b1-4)HexNAc"), "ignore_linkages")
  expect_no_warning(
    d <- motif_dag(g, "Hex(b1-4)HexNAc", ignore_linkages = TRUE)
  )
  expect_equal(d$counts[1, 1], 1)
  expect_no_warning(count_motifs(g, "Hex(b1-4)HexNAc", ignore_linkages = TRUE))
  expect_error(
    motif_dag(
      "{dHex(??-?)}Hex(??-?)HexNAc(??-",
      "Hex(??-",
      ignore_linkages = TRUE
    ),
    "floating"
  )
  expect_error(
    motif_dag("{6S}Hex(??-?)HexNAc(??-", "Hex(??-", ignore_linkages = TRUE),
    "floating"
  )
  both <- motif_dag(
    c(g, "Gal(b1-4)GlcNAc"),
    c(H = "Hex(??-", HN = g),
    ignore_linkages = TRUE
  )
  expect_equal(both$mono_type, "mixed")
  expect_true(all(both$counts == 1))
})

test_that("topological specifications retain their own matching constraints", {
  g <- "NeuAc(??-?)Hex(??-?)HexNAc(??-?)Hex(??-?)[HexNAc(??-?)Hex(??-?)]Hex(??-?)HexNAc(??-?)HexNAc(??-"
  for (spec in list(dynamic_motifs(2), branch_motifs())) {
    dag <- motif_dag(g, spec, ignore_linkages = TRUE)
    expect_equal(
      dag$counts,
      count_motifs(g, spec)[, dag$nodes$motif, drop = FALSE]
    )
    expect_equal(motif_parts(dag), motif_parts(motif_dag(g, spec)))
    expect_equal(sum(dag$counts), sum(motif_parts(dag)$counts))
  }
})
