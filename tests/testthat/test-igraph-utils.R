test_that("integer graph helpers preserve igraph results", {
  structure <- glyparse::auto_parse(
    "Gal(b1-3)[GlcNAc(a1-6)]GalNAc(a1-"
  )
  graph <- glyrepr::get_structure_graphs(structure)

  expect_identical(
    graph_vertex_attr(graph, "mono"),
    igraph::vertex_attr(
      graph,
      "mono",
      seq_len(igraph::vcount(graph))
    )
  )
  expect_identical(
    graph_edge_attr(graph, "linkage"),
    igraph::edge_attr(
      graph,
      "linkage",
      seq_len(igraph::ecount(graph))
    )
  )
  expect_identical(
    graph_degree(graph, mode = "out"),
    unname(igraph::degree(graph, mode = "out"))
  )
  expect_identical(
    graph_neighbor_ids(graph, 3L, mode = "out"),
    as.integer(igraph::neighbors(graph, 3L, mode = "out"))
  )
  expect_identical(
    graph_subcomponent_ids(graph, 3L, mode = "out"),
    as.integer(igraph::subcomponent(graph, 3L, mode = "out"))
  )
})

test_that("indexed graph attributes avoid deprecated igraph arguments", {
  graph <- igraph::make_ring(3, directed = FALSE)
  graph <- igraph::set_vertex_attr(graph, "mono", value = c("A", "B", "C"))
  graph <- igraph::set_edge_attr(graph, "linkage", value = c("a", "b", "c"))

  expect_no_warning(vertices <- graph_vertex_attr(graph, "mono", c(3L, 1L)))
  expect_no_warning(edges <- graph_edge_attr(graph, "linkage", c(2L, 1L)))
  expect_identical(vertices, c("C", "A"))
  expect_identical(edges, c("b", "a"))
  expect_identical(graph_vertex_attr(graph, "mono", integer()), character())
  expect_identical(graph_edge_attr(graph, "linkage", integer()), character())
})

test_that("structure levels preserve glyrepr classifications", {
  structures <- glyrepr::as_glycan_structure(c(
    intact = "Gal(b1-3)GalNAc(a1-",
    partial = "Gal(b1-?)GalNAc(a1-",
    topological = "Hex(??-?)HexNAc(??-",
    mixed = "Hex(b1-3)GalNAc(a1-",
    missing = NA_character_
  ))

  expect_identical(
    structure_mono_type(structures),
    glyrepr::get_mono_type(structures)
  )
  expect_identical(
    structure_level(structures),
    glyrepr::get_structure_level(structures)
  )
  expect_identical(
    structure_mono_type(glyrepr::glycan_structure()),
    character()
  )
  expect_identical(structure_level(glyrepr::glycan_structure()), character())
})

test_that("repeated matching does not retain graph weak references", {
  glycans <- glyparse::auto_parse(
    c(
      "Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(a1-4)GlcNAc(b1-",
      "Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(a1-4)GlcNAc(b1-"
    )
  )
  motifs <- glyparse::auto_parse(
    c(
      "Gal(b1-4)GlcNAc(b1-",
      "Man(a1-6)Man(b1-"
    )
  )
  repeat_matching <- function(n) {
    for (i in seq_len(n)) {
      have_motif(glycans, motifs[[1]])
      have_motifs(glycans, motifs)
      count_motif(glycans, motifs[[1]])
      match_motif(glycans, motifs[[1]])
    }
  }

  repeat_matching(20L)
  before <- gc(full = TRUE)[, "used"]
  repeat_matching(200L)
  after <- gc(full = TRUE)[, "used"]
  retained <- after - before

  expect_lt(unname(retained[["Ncells"]]), 1000)
  expect_lt(unname(retained[["Vcells"]]), 4000)
})
