# ========== Input Data Types ==========
test_that("wrong glycan types", {
  glycan <- igraph::make_empty_graph(directed = TRUE)
  motif <- glyparse::parse_iupac_condensed("Gal(b1-4)GalNAc(b1-")
  expect_error(
    have_motif(glycan, motif),
    "`glycans` must be a 'glyrepr_structure' object"
  )
})


test_that("wrong motif types", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- igraph::make_empty_graph(directed = TRUE)
  expect_error(
    have_motif(glycan, motif),
    "The `motif` argument must be a scalar vector"
  )
})


test_that("IUPAC-condensed used as input", {
  glycan <- "Gal(b1-3)[GlcNAc(b1-6)]GalNAc(b1-"
  motif <- "Gal(b1-3)GalNAc(b1-"
  expect_true(have_motif(glycan, motif))
})


test_that("auto_parse supports multiple glycan structure formats", {
  # Test IUPAC-condensed format
  glycan_iupac <- "Gal(b1-3)[GlcNAc(b1-6)]GalNAc(b1-"
  motif_iupac <- "Gal(b1-3)GalNAc(b1-"
  expect_true(have_motif(glycan_iupac, motif_iupac))

  # Test IUPAC-short format
  glycan_short <- "Galb3(GlcNAcb6)GalNAca-"
  motif_short <- "Galb3GalNAca-"
  expect_true(have_motif(glycan_short, motif_short))
})


test_that("empty glycans return empty results", {
  glycans <- glyrepr::glycan_structure()

  expect_identical(have_motif(glycans, "Gal(a1-"), logical())

  result <- have_motifs(glycans, "Gal(a1-")
  expect_identical(dim(result), c(0L, 1L))
  expect_type(result, "logical")
})


test_that("motif name used as input", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- "O-Glycan core 1"
  expect_true(have_motif(glycan, motif))
})


test_that("non-GGM motif names are not resolved as motif inputs", {
  info <- db_motif_info()
  non_ggm_info <- info[info$source_id != "GGM", ][1, ]

  expect_error(
    have_motif(non_ggm_info$glycan_structure, non_ggm_info$name),
    "Some motifs are neither valid glycan structures nor GGM database motif names"
  )
})


test_that("unkown motif name used as input", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- "unknown motif name"
  expect_error(
    have_motif(glycan, motif),
    "Some motifs are neither valid glycan structures nor GGM database motif names"
  )
})


test_that("unknown motif name error points to GGM motif info filter", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- "unknown motif name"
  err <- rlang::catch_cnd(have_motif(glycan, motif), classes = "error")

  expect_true(grepl(
    'Use `db_motif_info() |> dplyr::filter(source_id == "GGM")` to inspect valid GGM motif names.',
    conditionMessage(err),
    fixed = TRUE
  ))
})


test_that("unknown motif name error suggests similar GGM motif names", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- "O-glycan core 1"
  err <- rlang::catch_cnd(have_motif(glycan, motif), classes = "error")

  expect_match(conditionMessage(err), 'Did you mean "O-Glycan core 1"\\?')
})


test_that("unknown motif name error does not include parser parent details", {
  err <- rlang::catch_cnd(
    have_motif("Gal(a1-", "N-Glycan core bisected"),
    classes = "error"
  )

  expect_match(
    conditionMessage(err),
    'Did you mean "N-glycan core, bisected"\\?'
  )
  expect_false(grepl("Caused by error", conditionMessage(err), fixed = TRUE))
  expect_false(grepl("Can't parse", conditionMessage(err), fixed = TRUE))
})


test_that("GGM motif name resolution remains case-sensitive", {
  glycan <- glyrepr::as_glycan_structure("Gal(b1-4)GlcNAc(?1-")

  expect_no_error(have_motif(glycan, "i antigen"))
  expect_no_error(have_motif(glycan, "I antigen"))
  expect_error(
    have_motif(glycan, "I Antigen"),
    'Did you mean "I antigen"\\?'
  )
})


test_that("bad glycan structure", {
  glycan <- "bad structure"
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(b1-")
  expect_error(
    have_motif(glycan, motif),
    "Some glycans could not be parsed as valid glycan structures"
  )
})


test_that("warning when user-provided alignment is different from database", {
  glycan <- glyparse::parse_iupac_condensed("GlcNAc(b1-6)Gal(b1-3)GalNAc(a1-")
  motif <- "O-Glycan core 1"
  expect_warning(
    result <- have_motif(glycan, motif, alignment = "terminal"),
    "The provided alignment type.*is different from.*the motif's alignment type"
  )
  expect_false(result)
})

test_that("optional have_motif arguments must be named", {
  glycan <- glyrepr::o_glycan_core_1()
  motif <- "Gal(b1-3)GalNAc(a1-"

  expect_error(
    have_motif(glycan, motif, "whole"),
    "must be empty"
  )
  expect_true(have_motif(glycan, motif, alignment = "whole"))
})

test_that("optional have_motifs arguments must be named", {
  glycan <- glyrepr::o_glycan_core_1()
  motifs <- c("Gal(b1-3)GalNAc(a1-", "Gal(b1-")

  expect_error(
    have_motifs(glycan, motifs, "whole"),
    "must be empty"
  )

  result <- have_motifs(glycan, motifs, alignments = "whole")
  expect_true(is.matrix(result))
  expect_equal(ncol(result), 2L)
})


# ========== Monosaccharide Types ==========
test_that("concrete glycan and generic motif", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(?1-")
  motif <- glyrepr::convert_to_generic(motif)
  expect_true(have_motif(glycan, motif))
})


test_that("all-generic glycans and all-concrete motifs warn", {
  glycan <- glyrepr::o_glycan_core_2(mono_type = "generic")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(?1-")
  expect_snapshot_warning(have_motif(glycan, motif))
  expect_identical(suppressWarnings(have_motif(glycan, motif)), FALSE)

  generic_topological <- glyrepr::remove_linkages(glycan)
  concrete_topological <- glyrepr::remove_linkages(
    glyrepr::o_glycan_core_2()
  )
  expect_snapshot_warning(
    count_motif(generic_topological, concrete_topological)
  )

  glycans <- c(first = glycan, second = glycan)
  motifs <- glyparse::parse_iupac_condensed(c(
    first = "Gal(b1-3)GalNAc(?1-",
    second = "Gal(b1-4)GalNAc(?1-"
  ))
  expect_snapshot_warning(have_motifs(glycans, motifs))
  expect_identical(
    unname(suppressWarnings(have_motifs(glycans, motifs))),
    matrix(FALSE, nrow = 2L, ncol = 2L)
  )
})

test_that("all-topological glycans and higher-level motifs warn", {
  intact <- glyrepr::as_glycan_structure("Gal(b1-3)GalNAc(a1-")
  partial <- glyrepr::as_glycan_structure("Gal(b1-?)GalNAc(a1-")
  topological <- glyrepr::remove_linkages(intact)

  expect_no_warning(have_motif(intact, topological))
  expect_no_warning(have_motif(partial, intact))

  expect_snapshot_warning(have_motif(topological, intact))
  expect_identical(
    suppressWarnings(have_motif(topological, intact)),
    FALSE
  )

  glycans <- c(first = topological, second = topological)
  motifs <- c(intact = intact, partial = partial)
  expect_snapshot_warning(
    have_motifs(glycans, motifs)
  )
  expect_identical(
    unname(suppressWarnings(have_motifs(glycans, motifs))),
    matrix(FALSE, nrow = 2L, ncol = 2L)
  )

  expect_no_warning(
    have_motifs(
      c(intact = intact, topological = topological),
      c(topological = topological, intact = intact)
    )
  )
})

test_that("mixed motif residues keep strict and lenient matching rules", {
  glycans <- glyrepr::as_glycan_structure(c(
    compatible = "Gal(b1-3)GalNAc(a1-",
    concrete_mismatch = "Gal(b1-3)GlcNAc(a1-",
    generic_at_concrete = "Hex(b1-3)HexNAc(a1-"
  ))
  motif <- glyrepr::as_glycan_structure("Hex(b1-3)GalNAc(a1-")

  expect_identical(
    have_motif(glycans, motif),
    c(compatible = TRUE, concrete_mismatch = FALSE, generic_at_concrete = FALSE)
  )
  expect_identical(
    have_motif(glycans, motif, mode = "lenient"),
    c(compatible = TRUE, concrete_mismatch = FALSE, generic_at_concrete = TRUE)
  )
})

test_that("generic fuzzy motif residues match concrete glycans", {
  expect_identical(have_motif("GalNAc(a1-", "Hex?NAc(a1-"), TRUE)
})


test_that("fuzzy motif modifications match fully specified glycans", {
  cases <- tibble::tribble(
    ~glycan               , ~motif                ,
    "GalNAc(a1-"          , "Gal?NAc(a1-"         ,
    "HexNAc(?1-"          , "Hex?NAc(?1-"         ,
    "GlcN(a1-"            , "Glc?N(a1-"           ,
    "Neu5Ac(a2-"          , "Neu?Ac(a2-"          ,
    "Neu5Ac(a2-3)Gal(b1-" , "Neu?Ac(a2-3)Gal(b1-"
  )

  purrr::walk2(cases$glycan, cases$motif, function(glycan, motif) {
    expect_true(have_motif(glycan, motif))
  })
})


test_that("fuzzy motif modifications do not over-match glycans", {
  cases <- tibble::tribble(
    ~glycan       , ~motif        ,
    "Gal(a1-"     , "Gal?NAc(a1-" ,
    "Gal?NAc(a1-" , "GalNAc(a1-"  ,
    "Gal3Me(a1-"  , "Gal?NAc(a1-"
  )

  purrr::walk2(cases$glycan, cases$motif, function(glycan, motif) {
    expect_false(have_motif(glycan, motif))
  })
})


# ========== Basic Topologies ==========
test_that("simple positive case", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(?1-")
  expect_true(have_motif(glycan, motif))
})


test_that("simple negative case", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- glyparse::parse_iupac_condensed("Gal(b1-4)GalNAc(?1-")
  expect_false(have_motif(glycan, motif))
})


test_that("complex positive case", {
  glycan <- glyrepr::n_glycan_core()
  motif <- glyparse::parse_iupac_condensed("Man(b1-4)GlcNAc(b1-4)GlcNAc(?1-")
  expect_true(have_motif(glycan, motif))
})


test_that("complex negative case", {
  glycan <- glyrepr::n_glycan_core()
  motif <- glyparse::parse_iupac_condensed(
    "Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(?1-"
  )
  expect_false(have_motif(glycan, motif))
})


test_that("motif larger than glycan returns FALSE", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)Gal(b1-3)GalNAc(a1-")
  expect_false(have_motif(glycan, motif))
})


test_that("multiple instances of motif in glycan", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)Gal(b1-3)GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(a1-")
  expect_true(have_motif(glycan, motif))
})


# ========== Linkages =========
test_that("ignoring linkages", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- glyparse::parse_iupac_condensed("Gal(b1-4)GalNAc(?1-")
  expect_true(have_motif(glycan, motif, ignore_linkages = TRUE))
})


patrick::with_parameters_test_that("obscure linkages in glycan", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)Gal(b1-?)GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(a1-")
  expect_false(have_motif(glycan, motif))
})


patrick::with_parameters_test_that(
  "obscure linkages in motif",
  {
    glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)Gal(b1-3)GalNAc(a1-")
    motif_iupac <- stringr::str_glue("Gal({linkage})GalNAc(a1-")
    motif <- glyparse::parse_iupac_condensed(motif_iupac)
    expect_true(have_motif(glycan, motif))
  },
  linkage = c("b1-?", "b?-3", "b?-?", "??-?", "b1-3/6", "b1-6/3")
)


test_that("many obscure linkages in motif", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)Gal(b1-3)GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-?)Gal(b?-3)GalNAc(a1-")
  expect_true(have_motif(glycan, motif))
})


test_that("obscure linkage in motif but false", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)Gal(b1-3)GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b2-?)GalNAc(a1-")
  expect_false(have_motif(glycan, motif))
})


test_that("obscure linkage in both motif and glycan", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)Gal(b1-?)GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-?)GalNAc(a1-")
  expect_true(have_motif(glycan, motif))
})


test_that("obscure linkages on the same edge", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)Gal(b1-?)GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-?)GalNAc(a1-")
  expect_true(have_motif(glycan, motif))
})


test_that("obscure linkages on the same edge, motif obscurer", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)Gal(b1-?)GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(?1-?)GalNAc(a1-")
  expect_true(have_motif(glycan, motif))
})


# ========== Alignment ==========
test_that("have_motif distinguishes reducing-end alditols in every alignment", {
  forms <- c("Gal(b1-3)GalNAc(a1-", "Gal(b1-3)GalNAc-ol(a1-")
  for (alignment in c("substructure", "core", "terminal", "whole")) {
    expect_identical(
      have_motif(forms, forms[1], alignment = alignment),
      c(TRUE, FALSE)
    )
    expect_identical(
      have_motif(forms, forms[2], alignment = alignment),
      c(FALSE, TRUE)
    )
  }
})

test_that("whole alignment simple positive case", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- glyrepr::o_glycan_core_2()
  expect_true(have_motif(glycan, motif, alignment = "whole"))
})


test_that("whole alignment simple negative case", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- glyrepr::o_glycan_core_1()
  expect_false(have_motif(glycan, motif, alignment = "whole"))
})


test_that("whole alignment complex positive case", {
  glycan <- glyrepr::n_glycan_core()
  motif <- glyrepr::n_glycan_core()
  expect_true(have_motif(glycan, motif, alignment = "whole"))
})


test_that("whole alignment complex negative case", {
  glycan <- glyrepr::n_glycan_core()
  motif <- glyparse::parse_iupac_condensed(
    "Man(a1-3)Man(b1-4)GlcNAc(b1-4)GlcNAc(a1-"
  )
  expect_false(have_motif(glycan, motif, alignment = "whole"))
})


test_that("core alignment simple positive case", {
  glycan <- glyparse::parse_iupac_condensed("GlcNAc(b1-6)Gal(b1-6)Gal(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-6)Gal(a1-")
  expect_true(have_motif(glycan, motif, alignment = "core"))
})


test_that("core alignment simple negative case", {
  glycan <- glyparse::parse_iupac_condensed("GlcNAc(b1-6)Gal(b1-6)Gal(a1-")
  motif <- glyparse::parse_iupac_condensed("GlcNAc(b1-6)Gal(a1-")
  expect_false(have_motif(glycan, motif, alignment = "core"))
})


test_that("core alignment complex positive case", {
  glycan <- glyrepr::n_glycan_core()
  motif <- glyparse::parse_iupac_condensed("Man(b1-4)GlcNAc(b1-4)GlcNAc(?1-")
  expect_true(have_motif(glycan, motif, alignment = "core"))
})


test_that("core alignment complex negative case", {
  glycan <- glyrepr::n_glycan_core()
  motif <- glyparse::parse_iupac_condensed("Man(a1-6)Man(b1-4)GlcNAc(?1-")
  expect_false(have_motif(glycan, motif, alignment = "core"))
})


test_that("core alignment more complex positive case", {
  glycan <- glyparse::parse_iupac_condensed(
    "Man(a1-3)[Man(b1-6)]Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(?1-"
  )
  motif <- glyparse::parse_iupac_condensed("GlcNAc(b1-4)GlcNAc(?1-")
  expect_true(have_motif(glycan, motif, alignment = "core"))
})


test_that("core alignment more complex negative case", {
  glycan <- glyparse::parse_iupac_condensed(
    "Man(a1-3)[Man(b1-6)]Man(b1-4)GlcNAc(b1-4)[Fuc(a1-6)]GlcNAc(?1-"
  )
  motif <- glyparse::parse_iupac_condensed("Man(a1-6)Man(b1-4)GlcNAc(?1-")
  expect_false(have_motif(glycan, motif, alignment = "core"))
})


test_that("terminal alignment simple positive case", {
  glycan <- glyparse::parse_iupac_condensed("GlcNAc(b1-6)Gal(b1-6)Gal(?1-")
  motif <- glyparse::parse_iupac_condensed("GlcNAc(b1-6)Gal(?1-")
  expect_true(have_motif(glycan, motif, alignment = "terminal"))
})


test_that("terminal alignment simple negative case", {
  glycan <- glyparse::parse_iupac_condensed("GlcNAc(b1-6)Gal(b1-6)Gal(?1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-6)Gal(?1-")
  expect_false(have_motif(glycan, motif, alignment = "terminal"))
})


test_that("terminal alignment complex positive case", {
  glycan <- glyrepr::n_glycan_core()
  motif <- glyparse::parse_iupac_condensed("Man(a1-6)Man(b1-4)GlcNAc(?1-")
  expect_true(have_motif(glycan, motif, alignment = "terminal"))
})


test_that("terminal alignment complex negative case", {
  glycan <- glyrepr::n_glycan_core()
  motif <- glyparse::parse_iupac_condensed("Man(b1-4)GlcNAc(b1-4)GlcNAc(?1-")
  expect_false(have_motif(glycan, motif, alignment = "terminal"))
})


test_that("termimal alignment more complex positive case", {
  glycan <- glyparse::parse_iupac_condensed(
    "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc(b1-4)GlcNAc(?1-"
  )
  motif <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(?1-")
  expect_true(have_motif(glycan, motif, alignment = "terminal"))
})


test_that("terminal alignment more complex negative case", {
  glycan <- glyparse::parse_iupac_condensed(
    "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc(b1-4)GlcNAc(?1-"
  )
  motif <- glyparse::parse_iupac_condensed("Gal(b1-4)[Fuc(a1-3)]GlcNAc(?1-")
  expect_false(have_motif(glycan, motif, alignment = "terminal"))
})


test_that("custom alignment is same as database", {
  expect_false(have_motif(
    "Gal(b1-3)GalNAc(a1-3)GlcNAc(?1-",
    "O-Glycan core 1",
    alignment = "core"
  ))
  expect_true(have_motif(
    "Gal(b1-3)GalNAc(a1-",
    "O-Glycan core 1",
    alignment = "core"
  ))
})


test_that("custom alignment is different from database", {
  expect_warning(
    result <- have_motif(
      "Gal(b1-3)GalNAc(a1-3)GlcNAc(?1-",
      "O-Glycan core 1",
      alignment = "substructure"
    ),
    "The provided alignment type.*is different from.*the motif's alignment type"
  )
  expect_true(result)
})


# ========== Substituents ==========
test_that("substituents are considered", {
  glycan1 <- glyparse::parse_iupac_condensed(
    "Neu5Ac9Ac(a2-3)Gal(b1-4)GlcNAc(?1-"
  )
  glycan2 <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(?1-")

  expect_true(have_motif(glycan1, glycan1))
  expect_false(have_motif(glycan1, glycan2))
  expect_false(have_motif(glycan2, glycan1))
  expect_true(have_motif(glycan2, glycan2))
})


test_that("obscure substituent linkages in motif", {
  glycan <- glyparse::parse_iupac_condensed(
    "Neu5Ac9Ac(a2-3)Gal(b1-4)GlcNAc(?1-"
  )
  motif <- glyparse::parse_iupac_condensed("Neu5Ac?Ac(a2-3)Gal(b1-4)GlcNAc(?1-")
  expect_true(have_motif(glycan, motif))
})


test_that("obscure substituent linkages in glycan", {
  glycan <- glyparse::parse_iupac_condensed(
    "Neu5Ac9Ac(a2-3)Gal(b1-4)GlcNAc(?1-"
  )
  motif <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(?1-")
  expect_false(have_motif(glycan, motif))
})


test_that("multiple substituents in motif", {
  glycan1 <- glyparse::parse_iupac_condensed("Glc3Me6S(?1-")
  glycan2 <- glyparse::parse_iupac_condensed("Glc?Me6S(?1-")
  glycan3 <- glyparse::parse_iupac_condensed("Glc3Me(?1-")

  motif1 <- glyparse::parse_iupac_condensed("Glc3Me6S(?1-")
  motif2 <- glyparse::parse_iupac_condensed("Glc?Me6S(?1-")
  motif3 <- glyparse::parse_iupac_condensed("Glc3Me?S(?1-")
  motif4 <- glyparse::parse_iupac_condensed("Glc3Me(?1-")
  motif5 <- glyparse::parse_iupac_condensed("Glc(?1-")

  expect_true(have_motif(glycan1, motif1))
  expect_true(have_motif(glycan1, motif2))
  expect_true(have_motif(glycan1, motif3))
  expect_false(have_motif(glycan1, motif4))
  expect_false(have_motif(glycan1, motif5))
  expect_false(have_motif(glycan2, motif1))
  expect_true(have_motif(glycan2, motif2))
  expect_false(have_motif(glycan3, motif1))
})


test_that("substituents are not mandatory if strict_sub is FALSE", {
  glycan <- glyparse::parse_iupac_condensed(
    "Neu5Ac9Ac(a2-3)Gal(b1-4)GlcNAc(?1-"
  )
  motif <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(?1-")

  expect_true(have_motif(glycan, motif, strict_sub = FALSE))
  expect_false(have_motif(glycan, motif, strict_sub = TRUE))
})


# ========== Anomers ==========
test_that("anomer right for inside motif", {
  glycan <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(?1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-")
  expect_true(have_motif(glycan, motif))
})


patrick::with_parameters_test_that(
  "obscure anomer right for inside motifs",
  {
    glycan <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(?1-")
    motif <- glyparse::parse_iupac_condensed(motif_iupac)
    expect_true(have_motif(glycan, motif))
  },
  motif_iupac = c("Gal(?1-", "Gal(b?-", "Gal(??-")
)


test_that("anomer wrong for inside motif", {
  glycan <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(?1-")
  motif <- glyparse::parse_iupac_condensed("Gal(a1-")
  expect_false(have_motif(glycan, motif))
})


test_that("obscure anomer wrong for inside motif", {
  glycan <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(?1-")
  motif <- glyparse::parse_iupac_condensed("Gal(a?-")
  expect_false(have_motif(glycan, motif))
})


test_that("anomer right for core motif", {
  glycan <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-4)GlcNAc(b1-")
  expect_true(have_motif(glycan, motif))
})


test_that("anomer wrong for core motif", {
  glycan <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-4)GlcNAc(a1-")
  expect_false(have_motif(glycan, motif))
})


# ========== have_motifs ==========
test_that("have_motifs works with multiple motifs", {
  glycan1 <- as.character(glyrepr::o_glycan_core_2())
  glycan2 <- "Gal(b1-?)[GlcNAc(b1-6)]GalNAc(?1-"
  glycans <- c(glycan1, glycan2)
  names(glycans) <- c("core2", "test_glycan")

  motifs <- c(
    "Gal(b1-3)GalNAc(?1-",
    "Gal(b1-4)GalNAc(?1-",
    "GlcNAc(b1-6)GalNAc(?1-"
  )

  result <- have_motifs(glycans, motifs)

  expect_true(is.matrix(result))
  expect_equal(nrow(result), 2)
  expect_equal(ncol(result), 3)
  # IUPAC strings without names should have no colnames
  expect_null(colnames(result))
  expect_equal(rownames(result), c("core2", "test_glycan"))

  # Check specific results
  expect_true(result[1, 1]) # Gal(b1-3)GalNAc(?1-
  expect_false(result[1, 2]) # Gal(b1-4)GalNAc(?1-
  expect_true(result[1, 3]) # GlcNAc(b1-6)GalNAc(?1-

  expect_false(result[2, 1]) # Gal(b1-3)GalNAc(?1-
  expect_false(result[2, 2]) # Gal(b1-4)GalNAc(?1-
  expect_true(result[2, 3]) # GlcNAc(b1-6)GalNAc(?1-
})


test_that("have_motifs works without glycan names", {
  glycan1 <- glyrepr::o_glycan_core_2()
  glycan2 <- glyparse::parse_iupac_condensed(
    "Gal(b1-?)[GlcNAc(b1-6)]GalNAc(?1-"
  )
  glycans <- c(glycan1, glycan2)

  motifs <- c("Gal(b1-3)GalNAc(?1-", "GlcNAc(b1-6)GalNAc(?1-")

  result <- have_motifs(glycans, motifs)

  expect_true(is.matrix(result))
  expect_equal(nrow(result), 2)
  expect_equal(ncol(result), 2)
  # IUPAC strings without names should have no colnames
  expect_null(colnames(result))

  # Check that row names contain IUPAC strings
  expect_true(grepl("Gal\\(b1-3\\)", rownames(result)[1]))
  expect_true(grepl("Gal\\(b1-\\?\\)", rownames(result)[2]))
})


test_that("have_motifs works with different alignments", {
  glycan <- glyparse::parse_iupac_condensed(
    "Gal(a1-3)Gal(a1-4)Gal(a1-6)Gal(?1-"
  )
  glycans <- c(glycan, glycan)

  motifs <- c("Gal(a1-3)Gal(a1-4)Gal(?1-", "Gal(a1-4)Gal(a1-6)Gal(?1-")
  alignments <- c("core", "terminal")

  result <- have_motifs(glycans, motifs, alignments = alignments)

  expect_true(is.matrix(result))
  expect_equal(nrow(result), 2)
  expect_equal(ncol(result), 2)
})


test_that("have_motifs handles empty motifs", {
  glycan <- glyrepr::o_glycan_core_2()
  glycans <- c(glycan)
  motifs <- character(0)

  expect_error(have_motifs(glycans, motifs), "`motifs` cannot be empty")
})

test_that("have_motifs raises error for duplicate motifs (character)", {
  glycan <- glyrepr::o_glycan_core_2()
  glycans <- c(glycan)
  motifs <- c("Gal(b1-3)GalNAc(?1-", "Gal(b1-3)GalNAc(?1-")

  expect_error(
    have_motifs(glycans, motifs),
    "cannot have duplications"
  )
})

test_that("have_motifs raises error for duplicate motifs (database motif names)", {
  glycan <- glyrepr::o_glycan_core_2()
  glycans <- c(glycan)
  motifs <- c("O-Glycan core 1", "O-Glycan core 1")

  expect_error(
    have_motifs(glycans, motifs),
    "cannot have duplications"
  )
})

test_that("have_motifs raises error for duplicate motifs (glyrepr_structure)", {
  glycan <- glyrepr::o_glycan_core_2()
  glycans <- c(glycan)
  motifs <- glyparse::parse_iupac_condensed(c("Gal(b1-", "Gal(b1-"))

  expect_error(
    have_motifs(glycans, motifs),
    "cannot have duplications"
  )
})


test_that("have_motifs handles invalid motifs argument", {
  glycan <- glyrepr::o_glycan_core_2()
  glycans <- c(glycan)
  motifs <- 123

  expect_error(
    have_motifs(glycans, motifs),
    "`motifs` must be a 'glyrepr_structure' object"
  )
})


test_that("have_motifs handles mismatched alignments length", {
  glycan <- glyrepr::o_glycan_core_2()
  glycans <- c(glycan)
  motifs <- c(
    "Gal(b1-3)GalNAc(?1-",
    "GlcNAc(b1-6)GalNAc(?1-",
    "Gal(b1-4)GalNAc(?1-"
  )
  alignments <- c("substructure", "core") # length 2, motifs length 3

  expect_error(
    have_motifs(glycans, motifs, alignments = alignments),
    "`alignments` must be NULL, a single value, or have the same length as `motifs`"
  )
})


test_that("have_motifs works with single alignment for all motifs", {
  glycan1 <- glyrepr::o_glycan_core_2()
  glycan2 <- glyparse::parse_iupac_condensed(
    "Gal(b1-?)[GlcNAc(b1-6)]GalNAc(?1-"
  )
  glycans <- c(glycan1, glycan2)

  motifs <- c("Gal(b1-3)GalNAc(?1-", "GlcNAc(b1-6)GalNAc(?1-")

  result <- have_motifs(glycans, motifs, alignments = "substructure")

  expect_true(is.matrix(result))
  expect_equal(nrow(result), 2)
  expect_equal(ncol(result), 2)
})


test_that("have_motifs works with ignore_linkages", {
  glycan1 <- glyrepr::o_glycan_core_2()
  glycans <- c(glycan1)

  motifs <- c("Gal(b1-3)GalNAc(?1-", "Gal(b1-4)GalNAc(?1-")

  result_normal <- have_motifs(glycans, motifs, ignore_linkages = FALSE)
  result_ignore <- have_motifs(glycans, motifs, ignore_linkages = TRUE)

  # Use numeric indices since IUPAC strings without names have no colnames
  expect_false(result_normal[1, 2]) # Gal(b1-4)GalNAc(?1-
  expect_true(result_ignore[1, 2]) # Gal(b1-4)GalNAc(?1-
})


# ========== Monosaccharide Type Matching ==========
test_that("have_motif: concrete glycan matches generic motif", {
  # Man (concrete) should match Hex (generic)
  expect_true(have_motif("Man(?1-", "Hex(?1-"))
  expect_true(have_motif("Gal(?1-", "Hex(?1-"))
  expect_true(have_motif("Glc(?1-", "Hex(?1-"))
})

test_that("have_motif: generic glycan does not match concrete motif", {
  # Hex (generic) should not match Man (concrete) - names don't match
  expect_snapshot_warning(have_motif("Hex(?1-", "Man(?1-"))
  result <- vapply(
    c("Man(?1-", "Gal(?1-", "Glc(?1-"),
    \(motif) suppressWarnings(have_motif("Hex(?1-", motif)),
    logical(1L)
  )
  expect_identical(unname(result), c(FALSE, FALSE, FALSE))
})

test_that("have_motif: same type matches", {
  # Concrete vs concrete - exact match
  expect_true(have_motif("Man(?1-", "Man(?1-"))
  expect_true(have_motif("Gal(?1-", "Gal(?1-"))

  # Generic vs generic - exact match
  expect_true(have_motif("Hex(?1-", "Hex(?1-"))
  expect_true(have_motif("HexNAc(?1-", "HexNAc(?1-"))
})

test_that("have_motif: complex structures with type conversion", {
  # Complex structure: concrete glycan should match when motif is generic
  concrete_glycan <- "Gal(b1-3)GalNAc(?1-"
  generic_motif <- "Hex(b1-3)HexNAc(?1-"
  expect_true(have_motif(concrete_glycan, generic_motif))

  # Reverse should not match
  generic_glycan <- "Hex(b1-3)HexNAc(?1-"
  concrete_motif <- "Gal(b1-3)GalNAc(?1-"
  expect_snapshot_warning(
    have_motif(generic_glycan, concrete_motif)
  )
  expect_identical(
    suppressWarnings(have_motif(generic_glycan, concrete_motif)),
    FALSE
  )
})

test_that("have_motifs matches mixed glycans residue by residue", {
  glycan <- "Hex(b1-3)GalNAc(a1-"
  motifs <- c(
    "Hex(b1-3)HexNAc(a1-",
    "Gal(b1-3)GalNAc(a1-",
    "Hex(b1-3)GalNAc(a1-",
    "Gal(b1-3)HexNAc(a1-"
  )

  expect_identical(
    unname(have_motifs(glycan, motifs)[1, ]),
    c(TRUE, FALSE, TRUE, FALSE)
  )
})

test_that("have_motif: vectorized glycans with single motif", {
  # Test vectorized behavior with mixed types
  glycans <- c("Glc(?1-", "Man(?1-", "Gal(?1-")
  motif <- "Hex(?1-" # generic motif

  result <- have_motif(glycans, motif)

  expect_length(result, 3)
  expect_true(all(result)) # All should match the generic motif

  # Test with concrete motif
  motif <- "Man(?1-" # concrete motif
  result <- have_motif(glycans, motif)

  expect_length(result, 3)
  expect_false(result[1]) # Glc should not match Man
  expect_true(result[2]) # Man should match Man
  expect_false(result[3]) # Gal should not match Man
})

test_that("have_motif works for repeated glycans", {
  glycans <- c("Man(??-", "Man(??-", "Gal(??-", "Gal(??-", "GlcNAc(??-")
  motif <- "Hex(??-"

  result <- have_motif(glycans, motif)
  expect_equal(result, c(TRUE, TRUE, TRUE, TRUE, FALSE))
})

# ========== match_degree ==========
test_that("match_degree enforces degree constraints on selected nodes", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)[GlcNAc(b1-6)]GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(a1-")

  expect_true(have_motif(glycan, motif))
  expect_false(have_motif(glycan, motif, match_degree = c(FALSE, TRUE)))
  expect_false(have_motif(glycan, motif, match_degree = c(TRUE, TRUE)))
  expect_true(have_motif(glycan, motif, match_degree = c(TRUE, FALSE)))
  expect_true(have_motif(glycan, motif, match_degree = c(FALSE, FALSE)))
})

test_that("match_degree can ignore alignment", {
  glycan <- glyparse::parse_iupac_condensed("Gal(b1-3)[GlcNAc(b1-6)]GalNAc(a1-")
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(a1-")

  expect_true(have_motif(
    glycan,
    motif,
    alignment = "whole",
    match_degree = c(FALSE, FALSE)
  ))
})

test_that("match_degree controls degree in branched structures", {
  glycan <- glyparse::parse_iupac_condensed(
    "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc(b1-"
  )
  motif <- glyparse::parse_iupac_condensed("Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-")

  expect_true(have_motif(glycan, motif, match_degree = c(FALSE, FALSE, FALSE)))
  expect_false(have_motif(glycan, motif, match_degree = c(FALSE, FALSE, TRUE)))
  expect_true(have_motif(glycan, motif, match_degree = c(TRUE, TRUE, FALSE)))
})

test_that("have_motif validates match_degree", {
  glycan <- glyrepr::o_glycan_core_2()
  motif <- glyparse::parse_iupac_condensed("Gal(b1-3)GalNAc(a1-")

  expect_error(
    have_motif(glycan, motif, match_degree = "nope"),
    "match_degree.*logical"
  )
  expect_error(
    have_motif(glycan, motif, match_degree = logical()),
    "match_degree.*cannot be empty"
  )
  expect_error(
    have_motif(glycan, motif, match_degree = c(TRUE, TRUE, TRUE)),
    "match_degree.*length"
  )
})

test_that("have_motifs validates match_degree list", {
  glycans <- glyrepr::o_glycan_core_2()
  motifs <- glyparse::parse_iupac_condensed(c(
    "Gal(b1-3)GalNAc(a1-",
    "Gal(b1-4)GalNAc(a1-"
  ))

  expect_error(
    have_motifs(glycans, motifs, match_degree = TRUE),
    "match_degree.*list"
  )
  expect_error(
    have_motifs(glycans, motifs, match_degree = list(c(TRUE, FALSE))),
    "match_degree.*same length"
  )
  expect_error(
    have_motifs(glycans, motifs, match_degree = list(NULL, c(TRUE, FALSE))),
    "match_degree.*cannot be NULL"
  )
  expect_error(
    have_motifs(
      glycans,
      motifs,
      match_degree = list(c(TRUE, FALSE), c(TRUE, FALSE, TRUE))
    ),
    "match_degree.*length"
  )
})


# ========== Name Preservation ==========
test_that("have_motif preserves names from glycan_structure input", {
  glycan1 <- glyrepr::o_glycan_core_1()
  glycan2 <- glyrepr::o_glycan_core_2()
  glycans <- c(glycan1, glycan2)
  names(glycans) <- c("core1", "core2")

  result <- have_motif(glycans, "Gal(b1-3)GalNAc(?1-")
  expect_equal(names(result), c("core1", "core2"))
})

test_that("have_motif preserves names from character vector input", {
  glycans <- c("Gal(b1-3)GalNAc(?1-", "Gal(b1-3)Gal(b1-3)GalNAc(?1-")
  names(glycans) <- c("simple", "complex")

  result <- have_motif(glycans, "Gal(b1-3)GalNAc(?1-")
  expect_equal(names(result), c("simple", "complex"))
})

test_that("have_motif returns no names when input has no names", {
  glycans <- c("Gal(b1-3)GalNAc(?1-", "Gal(b1-3)Gal(b1-3)GalNAc(?1-")

  result <- have_motif(glycans, "Gal(b1-3)GalNAc(?1-")
  expect_null(names(result))
})

# ========== Database Motif Names as Column Names ==========
test_that("have_motifs uses database motif names as colnames when motifs unnamed", {
  glycans <- c(glyrepr::o_glycan_core_1(), glyrepr::o_glycan_core_2())
  names(glycans) <- c("core1", "core2")

  # Use database motif names without explicit names
  motifs <- c("O-Glycan core 1", "O-Glycan core 2")

  result <- have_motifs(glycans, motifs)
  expect_equal(rownames(result), c("core1", "core2"))
  expect_equal(colnames(result), c("O-Glycan core 1", "O-Glycan core 2"))
})

test_that("have_motifs preserves explicit motif names over database names", {
  glycans <- c(glyrepr::o_glycan_core_1(), glyrepr::o_glycan_core_2())
  names(glycans) <- c("core1", "core2")

  # Use database motif names WITH explicit names
  motifs <- c(m1 = "O-Glycan core 1", m2 = "O-Glycan core 2")

  result <- have_motifs(glycans, motifs)
  expect_equal(colnames(result), c("m1", "m2"))
})

test_that("have_motifs has no colnames when motifs are IUPAC strings without names", {
  glycans <- c(glyrepr::o_glycan_core_1(), glyrepr::o_glycan_core_2())
  names(glycans) <- c("core1", "core2")

  motifs <- c("Gal(b1-3)GalNAc(?1-", "Gal(b1-4)GalNAc(?1-")

  result <- have_motifs(glycans, motifs)
  expect_null(colnames(result))
})


# ========== Integration tests with dynamic_motifs and branch_motifs ==========
test_that("have_motifs works with dynamic_motifs()", {
  glycans <- glyrepr::as_glycan_structure(c(
    "Gal(b1-4)GlcNAc(b1-",
    "Man(b1-4)GlcNAc(b1-"
  ))

  result <- have_motifs(glycans, dynamic_motifs(max_size = 2))

  expect_type(result, "logical")
  expect_equal(dim(result), c(2, length(extract_motif(glycans, max_size = 2))))
})

test_that("have_motifs works with branch_motifs()", {
  glycans <- glyrepr::as_glycan_structure(
    "Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(a1-4)GlcNAc(b1-"
  )

  result <- have_motifs(glycans, branch_motifs())

  expect_type(result, "logical")
  expect_equal(nrow(result), 1)
  expect_true(ncol(result) > 0)
})

test_that("have_motifs works with db_motifs()", {
  glycans <- glyrepr::as_glycan_structure("Gal(b1-3)GalNAc(a1-")
  info <- db_motif_info()
  ggm_info <- info[info$source_id == "GGM", ]

  result <- have_motifs(glycans, db_motifs())
  expected_labels <- ggm_info$name
  missing_labels <- is.na(expected_labels) | expected_labels == ""
  expected_labels[missing_labels] <- paste0(
    ggm_info$source_id[missing_labels],
    ".",
    ggm_info$accession[missing_labels]
  )

  expect_type(result, "logical")
  expect_equal(dim(result), c(1, nrow(ggm_info)))
  expect_identical(colnames(result), expected_labels)
})

test_that("have_motifs works with selected db_motifs() source IDs", {
  glycans <- glyrepr::as_glycan_structure("Gal(b1-3)GalNAc(a1-")
  info <- db_motif_info()
  source_info <- info[info$source_id == "CCRC", ]

  result <- have_motifs(glycans, db_motifs(source_id = "CCRC"))
  expected_labels <- source_info$name
  missing_labels <- is.na(expected_labels) | expected_labels == ""
  expected_labels[missing_labels] <- paste0(
    source_info$source_id[missing_labels],
    ".",
    source_info$accession[missing_labels]
  )

  expect_type(result, "logical")
  expect_equal(dim(result), c(1, nrow(source_info)))
  expect_identical(colnames(result), expected_labels)
})

test_that("have_motifs errors when alignments specified with dynamic_motifs", {
  glycans <- glyrepr::as_glycan_structure("Gal(b1-4)GlcNAc(b1-")
  expect_error(
    have_motifs(glycans, dynamic_motifs(), alignments = "core"),
    "Cannot specify.*alignments"
  )
})

test_that("have_motifs errors when alignments specified with db_motifs", {
  glycans <- glyrepr::as_glycan_structure("Gal(b1-4)GlcNAc(b1-")
  expect_error(
    have_motifs(glycans, db_motifs(), alignments = "core"),
    "Cannot specify.*alignments"
  )
})

test_that("have_motifs errors when match_degree specified with branch_motifs", {
  glycans <- glyrepr::as_glycan_structure(
    "Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(a1-4)GlcNAc(b1-"
  )
  expect_error(
    have_motifs(glycans, branch_motifs(), match_degree = list(c(TRUE, TRUE))),
    "Cannot specify.*match_degree"
  )
})

# ========== IUPAC Column Names for dynamic_motifs and branch_motifs ==========
test_that("have_motifs returns IUPAC strings as colnames for dynamic_motifs", {
  glycans <- glyrepr::as_glycan_structure(c(
    "Gal(b1-4)GlcNAc(b1-",
    "Man(b1-4)GlcNAc(b1-"
  ))
  result <- have_motifs(glycans, dynamic_motifs(max_size = 2))

  # Column names should be the IUPAC strings of extracted motifs
  expect_type(colnames(result), "character")
  expect_equal(length(colnames(result)), ncol(result))
  # All column names should be valid IUPAC strings (non-empty)
  expect_true(all(nchar(colnames(result)) > 0))
})

test_that("have_motifs returns trimmed IUPAC strings as colnames for branch_motifs", {
  glycans <- glyrepr::as_glycan_structure(
    "Neu5Ac(a2-3)Gal(b1-4)GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(a1-4)GlcNAc(b1-"
  )
  result <- have_motifs(glycans, branch_motifs())

  # Column names should be present
  expect_type(colnames(result), "character")
  expect_equal(length(colnames(result)), ncol(result))
  expect_true(all(nchar(colnames(result)) > 0))

  # Column names should NOT contain the core suffix
  expect_false(any(grepl(
    ")Man(??-?)Man(??-?)GlcNAc(??-?)GlcNAc",
    colnames(result),
    fixed = TRUE
  )))
  expect_false(any(grepl(
    ")Hex(??-?)Hex(??-?)HexNAc(??-?)HexNAc",
    colnames(result),
    fixed = TRUE
  )))

  # Column names should end with the branch root linkage pattern (e.g., "GlcNAc(b1-")
  expect_true(all(grepl("\\([a-z]1-$", colnames(result))))
})

# ========== Lenient Mode ==========
test_that("lenient mode ignores obscure linkages", {
  glycans <- c(
    "Gal(b1-?)GalNAc(a1-",
    "Gal(?1-3)GalNAc(a1-",
    "Gal(b?-3)GalNAc(a1-",
    "Gal(b1-3/6)GalNAc(a1-",
    "Gal(??-?)GalNAc(a1-",
    "Gal(?1-6)GalNAc(a1-",
    "Gal(b1-4/6)GalNAc(a1-"
  )
  motif <- "Gal(b1-3)GalNAc(a1-"
  result <- have_motif(glycans, motif, mode = "lenient")
  expected <- c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE)
  expect_identical(result, expected)
})

test_that("lenient mode ignores obscure reducing end anomers", {
  glycans <- c(
    "Gal(b1-3)GalNAc(?1-",
    "Gal(b1-3)GalNAc(a?-",
    "Gal(b1-3)GalNAc(b?-"
  )
  motif <- "Gal(b1-3)GalNAc(a1-"
  result <- have_motif(glycans, motif, mode = "lenient")
  expected <- c(TRUE, TRUE, FALSE)
  expect_identical(result, expected)
})

test_that("lenient mode matches generic to concrete monosaccharides", {
  glycans <- c("Hex(??-?)HexNAc(??-", "HexNAc(??-?)HexNAc(??-")
  motif <- "Gal(??-?)GalNAc(??-"
  result <- have_motif(glycans, motif, mode = "lenient")
  expected <- c(TRUE, FALSE)
  expect_identical(result, expected)
})

test_that("lenient mode ignores obscure substituent linkages", {
  glycans <- c(
    "Glc?Me6S(?1-",
    "Glc3Me?S(?1-",
    "Glc4Me6S(?1-",
    "Glc3Me4S(?1-"
  )
  motif <- "Glc3Me6S(?1-"

  expect_false(have_motif(glycans[[1]], motif))
  expect_identical(
    have_motif(glycans, motif, mode = "lenient"),
    c(TRUE, TRUE, FALSE, FALSE)
  )
})

test_that("lenient mode matches substituents one-to-one", {
  repeated_unknown_glycan <- glyparse::parse_iupac_condensed("Glc?Me(?1-")
  graphs <- attr(repeated_unknown_glycan, "graphs")
  graphs[[1]] <- igraph::set_vertex_attr(
    graphs[[1]],
    "sub",
    value = "?Me,?Me"
  )
  attr(repeated_unknown_glycan, "graphs") <- graphs

  single_unknown_glycan <- glyparse::parse_iupac_condensed("Glc?Me(?1-")

  expect_true(have_motif(
    single_unknown_glycan,
    "Glc3Me(?1-",
    mode = "lenient"
  ))
  expect_false(have_motif(
    single_unknown_glycan,
    "Glc3Me4Me(?1-",
    mode = "lenient"
  ))
  expect_false(have_motif(
    repeated_unknown_glycan,
    "Glc3Me(?1-",
    mode = "lenient"
  ))
  expect_true(have_motif(
    repeated_unknown_glycan,
    "Glc3Me4Me(?1-",
    mode = "lenient"
  ))
})

test_that("mode is validated", {
  expect_error(
    have_motif("Gal(?1-", "Gal(a1-", mode = "loose"),
    "`mode` must be"
  )
})

# ========== Floating Structures ==========
test_that("motif in a floating part can be detected", {
  glycan <- "{Gal(a1-3)Glc(a1-3)}Man(a1-3)[Man(a1-6)]GlcNAc(b1-"
  motif <- "Gal(a1-3)Glc(a1-"
  expect_true(have_motif(glycan, motif))
})

test_that("motif in a non-floating part can be detected", {
  glycan <- "{Gal(a1-3)Glc(a1-3)}Man(a1-3)[Man(a1-6)]GlcNAc(b1-"
  motif <- "Man(a1-3)GlcNAc(b1-"
  expect_true(have_motif(glycan, motif))
})

test_that("strict-floating mode works", {
  # In the strict-floating mode, a motif is regarded to exist
  # only if it appears in all possible glycans derived from the floating parts.
  motif <- "Gal(a1-3)Man(a1-"
  glycans <- c(
    "{Gal(a1-3)}Man(a1-3)[Glc(a1-6)]GlcNAc(b1-", # implicit floating
    "{Gal(a1-3)|2,3}Man(a1-3)[Glc(a1-6)]GlcNAc(b1-", # good on one parents
    "{Gal(a1-3)|2,3}Man(a1-3)[Man(a1-6)]GlcNAc(b1-" # good on both parents
  )

  res1 <- have_motif(glycans, motif) # defaults to use strict-floating
  res2 <- have_motif(glycans, motif, strict_floating = TRUE)

  expect_identical(res1, c(FALSE, FALSE, TRUE))
  expect_identical(res1, res2)
})

test_that("lenient-floating mode works", {
  # In the lenient-floating mode, a motif is regarded to exist
  # as long as it appears in one possible glycan derived from the floating parts.
  motif <- "Gal(a1-3)Man(a1-"
  glycans <- c(
    "{Gal(a1-3)}Man(a1-3)[Man(a1-6)]GlcNAc(b1-", # implicit floating
    "{Gal(a1-3)|2,3}Man(a1-3)[Glc(a1-6)]GlcNAc(b1-", # good on one parents
    "{Gal(a1-3)|2,3}Man(a1-3)[Man(a1-6)]GlcNAc(b1-" # good on both parents
  )

  res1 <- have_motif(glycans, motif, strict_floating = FALSE)
  res2 <- have_motif(glycans, motif, strict_floating = FALSE)

  expect_identical(res1, c(TRUE, TRUE, TRUE))
  expect_identical(res1, res2)
})

test_that("have_motif works for multiple floating parts", {
  motif <- "Gal(a1-3)Man(a1-"
  glycan <- "{Gal(a1-3)|3,4}{Glc(a1-3)|3,4}Man(a1-3)[Man(a1-6)]GlcNAc(b1-"
  expect_true(have_motif(glycan, motif, strict_floating = FALSE))
})

test_that("have_motif detects new motifs assembled from two floating parts", {
  motif <- "Gal(a1-3)[Gal(a1-4)]Man(a1-"
  glycan <- "{Gal(a1-3)|3,4}{Gal(a1-4)|3,4}Man(a1-3)[Man(a1-6)]GlcNAc(b1-"
  expect_true(have_motif(glycan, motif, strict_floating = FALSE))
})

test_that("have_motifs aggregates floating localizations per motif", {
  glycan <- "{Gal(a1-3)|2,3}Man(a1-3)[Glc(a1-6)]GlcNAc(b1-"
  motifs <- c(
    gal_man = "Gal(a1-3)Man(a1-",
    gal_glc = "Gal(a1-3)Glc(a1-"
  )

  expect_identical(
    unname(have_motifs(glycan, motifs, strict_floating = TRUE)),
    matrix(c(FALSE, FALSE), nrow = 1L)
  )
  expect_identical(
    unname(have_motifs(glycan, motifs, strict_floating = FALSE)),
    matrix(c(TRUE, TRUE), nrow = 1L)
  )
})

test_that("floating substituents use strict-floating aggregation", {
  glycans <- glyrepr::as_glycan_structure(c(
    floating = "{6S}Gal(a1-3)Glc(a1-",
    ordinary = "Gal6S(a1-3)Glc(a1-"
  ))
  motif <- glyrepr::as_glycan_structure("Gal6S(a1-")

  expect_identical(
    have_motif(glycans, motif, strict_floating = TRUE),
    c(floating = FALSE, ordinary = TRUE)
  )
  expect_identical(
    have_motif(glycans, motif, strict_floating = FALSE),
    c(floating = TRUE, ordinary = TRUE)
  )
})

test_that("have_motifs aggregates floating substituents per motif", {
  glycan <- glyrepr::as_glycan_structure(
    c(sample = "{6S}Gal(a1-3)Glc(a1-")
  )
  motifs <- glyrepr::as_glycan_structure(c(
    gal = "Gal6S(a1-",
    glc = "Glc6S(a1-"
  ))

  strict <- matrix(
    c(FALSE, FALSE),
    nrow = 1L,
    dimnames = list("sample", c("gal", "glc"))
  )
  possible <- matrix(
    c(TRUE, TRUE),
    nrow = 1L,
    dimnames = list("sample", c("gal", "glc"))
  )
  expect_identical(
    have_motifs(glycan, motifs, strict_floating = TRUE),
    strict
  )
  expect_identical(
    have_motifs(glycan, motifs, strict_floating = FALSE),
    possible
  )
})

test_that("floating parts in motifs are rejected clearly", {
  expect_snapshot(
    have_motif(
      "Gal(a1-3)Man(a1-",
      "{Gal(a1-3)}Man(a1-3)GlcNAc(b1-"
    ),
    error = TRUE
  )
})

test_that("floating substituents in motifs are rejected clearly", {
  expect_snapshot(
    have_motif(
      "Gal6S(a1-3)Glc(a1-",
      "{6S}Gal(a1-3)Glc(a1-"
    ),
    error = TRUE
  )
})
