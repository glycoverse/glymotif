# Changelog

## glymotif (development version)

- Motif matching avoids deprecated attribute-access arguments in igraph
  3.0.0, while retaining compatibility with earlier versions.
  ([@schochastics](https://github.com/schochastics),
  [\#71](https://github.com/glycoverse/glymotif/issues/71),
  [\#72](https://github.com/glycoverse/glymotif/issues/72))
- [`motif_dag()`](https://glycoverse.github.io/glymotif/dev/reference/motif_dag.md)
  and
  [`motif_parts()`](https://glycoverse.github.io/glymotif/dev/reference/motif_dag.md)
  support generic glycan topologies with generic motifs. Use
  `ignore_linkages = TRUE` or fully unlinked patterns.
  ([\#70](https://github.com/glycoverse/glymotif/issues/70))
- New
  [`motif_dag()`](https://glycoverse.github.io/glymotif/dev/reference/motif_dag.md)
  orders motifs by structural containment on measured glycans, and
  [`motif_parts()`](https://glycoverse.github.io/glymotif/dev/reference/motif_dag.md)
  counts mutually exclusive child contexts and residual occurrences.
  ([\#70](https://github.com/glycoverse/glymotif/issues/70))
- [`have_motif()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motif()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  [`match_motif()`](https://glycoverse.github.io/glymotif/dev/reference/match_motif.md),
  and their batch and graph variants distinguish reducing-end alditols
  from ordinary residues in every alignment. Use a motif such as
  `GalNAc-ol` to match that alditol.
  ([\#68](https://github.com/glycoverse/glymotif/issues/68))
- Motif extraction preserves alditol status only when the fragment
  retains the original reducing end, and no longer deduplicates reduced
  and ordinary motifs together.
- [`extract_branch_motif()`](https://glycoverse.github.io/glymotif/dev/reference/extract_branch_motif.md)
  now skips glycans without an N-glycan core, as its warning promises,
  and handles missing glycans without an error.

## glymotif 1.0.1

CRAN release: 2026-10-22

- Fixed installation from source on older versions of R.
  ([\#61](https://github.com/glycoverse/glymotif/issues/61))

## glymotif 1.0.0

CRAN release: 2026-10-07

- [`extract_motif()`](https://glycoverse.github.io/glymotif/dev/reference/extract_motif.md)
  and
  [`extract_branch_motif()`](https://glycoverse.github.io/glymotif/dev/reference/extract_branch_motif.md)
  extract motifs faster while preserving motif order.
  ([\#59](https://github.com/glycoverse/glymotif/issues/59))
- [`have_motif()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motif()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  [`match_motif()`](https://glycoverse.github.io/glymotif/dev/reference/match_motif.md),
  and their plural variants now use C++ for structure matching, reducing
  overhead in batch analyses.
  ([\#58](https://github.com/glycoverse/glymotif/issues/58))

## glymotif 0.19.0

### New features

- [`have_motif()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motif()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  [`match_motif()`](https://glycoverse.github.io/glymotif/dev/reference/match_motif.md),
  and their plural and graph-level variants now support glycans with
  unresolved floating parts and substituents; `strict_floating` selects
  all-localization or any-localization aggregation for logical and count
  results, while graph-level mappings preserve original node indices.
  ([\#56](https://github.com/glycoverse/glymotif/issues/56))
- Motif matching and branch extraction now support mixed generic and
  concrete residues within structures and across vectors, using
  residue-wise matching semantics.
  ([\#55](https://github.com/glycoverse/glymotif/issues/55))

### Improvements

- [`have_motif()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motif()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  [`match_motif()`](https://glycoverse.github.io/glymotif/dev/reference/match_motif.md),
  and their plural and graph-level variants now prune incompatible
  residues, substituents, linkages, anomers, alignments, and degrees
  during graph search, substantially reducing work for mixed and
  wildcard-rich motifs.
  ([\#57](https://github.com/glycoverse/glymotif/issues/57))

## glymotif 0.18.1

## glymotif 0.18.0

### Breaking changes

- `add_motifs_int()` and `add_motifs_lgl()` are removed; use
  [`count_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md)
  or
  [`have_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md)
  with your data-manipulation workflow instead.
  ([\#53](https://github.com/glycoverse/glymotif/issues/53))

### Improvements

- Motif matching and extraction functions now avoid accumulating graph
  references across repeated calls, preventing progressive slowdowns in
  long-running R sessions.
  ([\#52](https://github.com/glycoverse/glymotif/issues/52))

## glymotif 0.17.3

- [`extract_branch_motif()`](https://glycoverse.github.io/glymotif/dev/reference/extract_branch_motif.md)
  now warns, rather than errors, for glycans without the N-glycan core,
  returning no branch motifs for those inputs.
  ([\#51](https://github.com/glycoverse/glymotif/issues/51))
- Motif matching and extraction now use optimized graph searches and
  candidate filtering, substantially reducing runtime for batch analyses
  and dynamic-motif extraction while preserving fuzzy-modification
  matching. ([\#50](https://github.com/glycoverse/glymotif/issues/50))

## glymotif 0.17.2

- Documentation now recommends `GlycomicSE` and `GlycoproteomicSE`
  containers and the `mutate_row()` replacement for deprecated
  motif-annotation helpers as part of Stage II of glycoverse/glyexp#15.
  ([\#49](https://github.com/glycoverse/glymotif/issues/49))

## glymotif 0.17.1

- Examples for `add_motifs_int()` now run with both legacy and current
  `glyexp` containers and use valid condensed IUPAC glycans.

## glymotif 0.17.0

### Breaking changes

- Motif matching, graph matching, extraction, and viewing helpers now
  require optional arguments after the required inputs to be supplied by
  name; update positional calls to use explicit argument names
  ([\#48](https://github.com/glycoverse/glymotif/issues/48)).

### New features

- Motif matching functions gain `mode = "lenient"` so lower-information
  glycans can match more specific motifs while concrete mismatches still
  fail ([\#45](https://github.com/glycoverse/glymotif/issues/45)).

### Minor improvements and bug fixes

- `add_motifs_lgl()` and `add_motifs_int()` are deprecated. Use
  [`dplyr::mutate()`](https://dplyr.tidyverse.org/reference/mutate.html)
  or `glyexp::mutate_var()` with `tibble::as_tibble(have_motifs(...))`
  or `tibble::as_tibble(count_motifs(...))` instead
  ([\#44](https://github.com/glycoverse/glymotif/issues/44)).

## glymotif 0.16.1

### Minor improvements and bug fixes

- Handle empty glycans in motif matching. (75c74e6)

## glymotif 0.16.0

### Breaking changes

- [`db_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/db_motifs.md)
  no longer returns a character vector of motif names. It now returns a
  `db_motifs_spec` object that should be passed directly to the `motifs`
  argument of
  [`have_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  [`match_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/match_motif.md),
  `add_motifs_lgl()`, and `add_motifs_int()`. Specifying `alignments`,
  `ignore_linkages`, `strict_sub`, or `match_degree` is no longer valid.
  ([\#35](https://github.com/glycoverse/glymotif/issues/35))
- [`get_motif_structure()`](https://glycoverse.github.io/glymotif/dev/reference/get_motif_structure.md),
  [`get_motif_alignment()`](https://glycoverse.github.io/glymotif/dev/reference/get_motif_structure.md),
  and
  [`is_known_motif()`](https://glycoverse.github.io/glymotif/dev/reference/is_known_motif.md)
  are deprecated. Use
  [`db_motif_info()`](https://glycoverse.github.io/glymotif/dev/reference/db_motif_info.md)
  to inspect database motifs instead.
  ([\#35](https://github.com/glycoverse/glymotif/issues/35))
- `get_motif_aglycon()` are removed.
  ([\#32](https://github.com/glycoverse/glymotif/issues/32))

### New features

- Add
  [`db_motif_info()`](https://glycoverse.github.io/glymotif/dev/reference/db_motif_info.md)
  to return a tibble of all built-in database motifs, including their
  names, structures, and alignments.
  ([\#35](https://github.com/glycoverse/glymotif/issues/35))
- Expand the built-in motif database to include additional GlycoMotif
  collections. Now there are 904 unique motifs.
  ([\#36](https://github.com/glycoverse/glymotif/issues/36))

### Minor improvements and bug fixes

- Warn on mismatched motif structure levels in matching.
  ([\#38](https://github.com/glycoverse/glymotif/issues/38))
- Unknown GGM motif names now trigger an error with suggestions for
  similar known motif names.
  ([\#39](https://github.com/glycoverse/glymotif/issues/39))

## glymotif 0.15.0

### New features

- Add low-level motif matching functions
  [`.g_have_motif()`](https://glycoverse.github.io/glymotif/dev/reference/dot-g_motif.md),
  [`.g_count_motif()`](https://glycoverse.github.io/glymotif/dev/reference/dot-g_motif.md),
  and
  [`.g_match_motif()`](https://glycoverse.github.io/glymotif/dev/reference/dot-g_motif.md)
  that work directly with igraph objects for package developers
  ([\#31](https://github.com/glycoverse/glymotif/issues/31)).

## glymotif 0.14.2

### Minor improvements and bug fixes

- Performance optimization for motif matching
  ([\#28](https://github.com/glycoverse/glymotif/issues/28),
  [\#29](https://github.com/glycoverse/glymotif/issues/29),
  [\#30](https://github.com/glycoverse/glymotif/issues/30)).

## glymotif 0.14.1

### Minor improvements and bug fixes

- Fix fuzzy residue matching for `Gal?NAc` and related motifs
  ([\#27](https://github.com/glycoverse/glymotif/issues/27)).

## glymotif 0.14.0

### New features

- Add
  [`view_motif()`](https://glycoverse.github.io/glymotif/dev/reference/view_motif.md)
  to visualize motif structures with `glydraw`
  ([\#21](https://github.com/glycoverse/glymotif/issues/21)).

### Minor improvements and bug fixes

- Performance optimization for all motif matching functions
  ([\#23](https://github.com/glycoverse/glymotif/issues/23),
  [\#24](https://github.com/glycoverse/glymotif/issues/24)).
- Update internal data management strategy so that
  [`library(glymotif)`](https://glycoverse.github.io/glymotif/) does not
  have time delay due anymore
  ([\#25](https://github.com/glycoverse/glymotif/issues/25)).
- Fix an error about return value type in the documentation of
  [`get_motif_structure()`](https://glycoverse.github.io/glymotif/dev/reference/get_motif_structure.md).

## glymotif 0.13.1

### Minor improvements and bug fixes

- Update dependency strategy to use the r-universe repo.

## glymotif 0.13.0

### Breaking changes

- `all_motifs()` is renamed to
  [`db_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/db_motifs.md).
  ([\#11](https://github.com/glycoverse/glymotif/issues/11))
- Remove “exact” alignment type from `alignment` and `alignments`
  arguments. This alignment type was introduced in v0.12.0 but is
  problematic. ([\#9](https://github.com/glycoverse/glymotif/issues/9))

### New features

- Add a `match_degree` argument to all motif matching functions.
  `match_degree` provides a more delicate way to control the alignment
  of each monosaccharide residue.
  ([\#10](https://github.com/glycoverse/glymotif/issues/10))
- Add
  [`dynamic_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/dynamic_motifs.md)
  and
  [`branch_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/branch_motifs.md)
  for better dynamic motif matching UX.
  ([\#14](https://github.com/glycoverse/glymotif/issues/14))
- Add a `including_core` parameter to
  [`extract_branch_motif()`](https://glycoverse.github.io/glymotif/dev/reference/extract_branch_motif.md).
  ([\#13](https://github.com/glycoverse/glymotif/issues/13))

### Minor improvements and bug fixes

- Update outdated documentations about naming behavior introduced in
  v0.12.2.

## glymotif 0.12.2

### Minor improvements and fixes

- Add validation to raise an error when `motifs` parameter contains
  duplicates in
  [`have_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  [`match_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/match_motif.md),
  `add_motifs_lgl()` and `add_motifs_int()`.
  ([\#8](https://github.com/glycoverse/glymotif/issues/8))
- Update all motif functions to properly preserve and use names from
  input vectors, taking advantage of glyrepr 0.10.0’s support for names
  on glycan structure vectors.
  ([\#5](https://github.com/glycoverse/glymotif/issues/5))([\#6](https://github.com/glycoverse/glymotif/issues/6))

## glymotif 0.12.1

### Minor improvements and fixes

- Adapt to glyrepr 0.10.0.

## glymotif 0.12.0

We introduce the “dynamic motif” feature in this release. Instead of
specifying motifs manually or using motifs from the database, you can
now extract motifs existing in your set of glycans. Two functions,
`extract_motifs()` and `extract_motifs_lgl()`, are added for this
purpose.

### New features

- Add
  [`extract_motif()`](https://glycoverse.github.io/glymotif/dev/reference/extract_motif.md)
  to find all unique substructures (motifs) in a set of glycans. This
  function is suitable for motif finding in small glycans like O-GalNAc
  glycans.
- Add
  [`extract_branch_motif()`](https://glycoverse.github.io/glymotif/dev/reference/extract_branch_motif.md)
  to find all branching motifs in a set of N-glycans. This function is
  particular useful for N-glycan motif finding, where antennary patterns
  can be versatile.
- The `alignment` or `alignments` argument of all related functions now
  supports a new alignment type: “exact”. This type of alignment works
  the best with
  [`extract_branch_motif()`](https://glycoverse.github.io/glymotif/dev/reference/extract_branch_motif.md)
  results.

## glymotif 0.11.2

### Minor improvements and fixes

- glymotif now depends on the CRAN version of glyparse.

## glymotif 0.11.1

### Minor improvements and fixes

- glymotif now depends on the CRAN version of glyrepr.

## glymotif 0.11.0

### New features

- [`have_motif()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`have_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motif()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  and
  [`count_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md)
  now support a new argument `strict_sub` to control the strictness of
  substituent matching.The argument defaults to `TRUE`, to be consistent
  with the previous behavior. When `strict_sub` is `FALSE`, the
  substituent is optional in the motif, so the glycan “Neu5Ac9Ac(a2-”
  can match the motif “Neu5Ac(a2-”.

## glymotif 0.10.0

### New features

- `add_motifs_int()` and `add_motifs_lgl()` now support data frames as
  input.

### Minor improvements and bug fixes

- Fix a bug introduced by igraph v2.2.0.
- Performance optimization for the core algorithm.

## glymotif 0.9.1

### Minor improvements and bug fixes

- Fix bugs introduced by the breaking changes in `glyexp` 0.10.0.

## glymotif 0.9.0

### Breaking changes

- Remove `quantify_motifs()`. This function is reimplemented in the
  `glydet` package, with more features and better performance.

## glymotif 0.8.1

### Minor improvements and bug fixes

- `quantify_motifs()` now returns a `glyexp::experiment()` object with
  “traitomics” type for glycomics data, and “traitproteomics” type for
  glycoproteomics data, instead of “traitomics” for all input.

## glymotif 0.8.0

### New features

- `quantify_motifs()` has been totally rewritten. Serious bug about
  column aggregation with descriptional columns about glycan structures
  are fixed. The function now behaves like `glydet::derive_traits()`,
  adding back columns in `var_info` only when they have “many-to-one”
  relationship with glycosites (unique combinations of `protein` and
  `protein_site`).
- `quantify_motifs()`, `add_motifs_int()`, and `add_motifs_lgl()` now
  support a character vector ofglycan structure strings as the
  “glycan_structure” column in `var_info`.

### Minor improvements and bug fixes

- Add a section in the Get Started vignette about ambiguity handling.
- Update the “Working with glyexp” vignette to use
  `glyexp::real_experiment`.
- Update the URL of GlycoMotif in the documentation of `all_motifs()`.
- Remove old “N-glycans” vignette from README.

## glymotif 0.7.0

### Breaking changes

- Remove `add_comp_descriptions()`, `add_glycan_descriptions()`,
  `add_struct_descriptions()`, `describe_n_glycans()`,
  `has_bisecting()`, `is_n_glycan()`, `n_antennae()`, `n_arm_fuc()`,
  `n_core_fuc()`, `n_gal()`, `n_glycan_type()`, `n_terminal_gal()`.
  These functions are replaced by functions in the `glydet` package now.

### Minor improvements and bug fixes

- Update dependencies to depend on release versions of glycoverse
  packages.
- `quantify_motifs()` now returns a `glyexp::experiment()` object with
  “traitomics” type instead of “motifomics”.

## glymotif 0.6.2

### Minor improvements and bug fixes

- Fix bugs introduced by the breaking changes in `glyrepr` v0.7.0.

## glymotif 0.6.1

### Minor improvements and bug fixes

- Fix some incorrect structure strings in tests and vignettes.

## glymotif 0.6.0

### Breaking changes

- `available_motifs()` is renamed to `all_motifs()`.

### New features

- Add
  [`match_motif()`](https://glycoverse.github.io/glymotif/dev/reference/match_motif.md)
  and
  [`match_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/match_motif.md)
  to find all occurrences of the given motif(s) in the glycans.
  Node-to-node mapping is returned for each match.

## glymotif 0.5.0

### Breaking changes

- Remove support for omitted reducing-end anomers in IUPAC-condensed
  strings. Strings like “Gal(b1-3)GlcNAc” are no longer valid. You must
  specify the anomer of the reducing-end monosaccharide,
  e.g. “Gal(b1-3)GlcNAc(b1-”.
- N-glycan functions now raise a warning when the input glycans are not
  N-glycans and return `NA` for those glycans, instead of throwing an
  error.

### New features

- Add support for multiple glycan structure string formats in all
  functions. This includes IUPAC-condensed, IUPAC-short, IUPAC-extended,
  GlycoCT, WURCS, pGlyco-style, and StrucGP-style.
- All N-glycan functions now support vectorization, including
  `is_n_glycan()`, `n_glycan_type()`, `has_bisecting()`, `n_antennae()`,
  `n_core_fuc()`, `n_arm_fuc()`, `n_gal()`, and `n_terminal_gal()`.

### Minor improvements and bug fixes

- Update vignettes to explicitly include reducing-end anomers in
  IUPAC-condensed strings.
- Fix a bug that pausimannose-type glycans are not correctly recognized
  in `describe_n_glycans()`.

## glymotif 0.4.4

### Minor improvements and bug fixes

- Update vignette “Working with glyexp” to reflect the changes in
  `glyread` v0.5.0.

## glymotif 0.4.3

### Minor improvements and bug fixes

- Huge (really huge) performance optimization: all motif matching
  functions in this package now speed up 1000x, thanks to the fix of a
  performance bug about monosaccharide type conversion.

## glymotif 0.4.2

### Minor improvements

- Better error messages for invalid input.

## glymotif 0.4.1

### Bug fixes

- Fix a major bug in `quantify_motifs()`.

## glymotif 0.4.0

### Major changes

- Add `quantify_motifs()` to quantify motifs in a
  `glyexp::experiment()`.

### Minor improvements

- Split the “Get Started” vignette into three:
  - The new “Get Started” vignette, only covering basic motif matching
    functions.
  - A new “N-Glycans” vignette, covering N-glycan-specific functions.
  - A new “Working with `glyexp::experiment()`” vignette, covering the
    integration with `glyexp::experiment()`.

## glymotif 0.3.1

### Minor improvements

- Update the documentation to reflect the naming rules of the return
  values of
  [`have_motif()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`have_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motif()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  and
  [`count_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md).

## glymotif 0.3.0

### Major changes

- Add `add_glycan_descriptions()`, `add_struct_descriptions()`, and
  `add_comp_descriptions()`. These functions are moved from `glyexp` to
  `glymotif` for better separation of concerns.
- Add `add_motifs_int()` and `add_motifs_lgl()` for adding motif
  annotations to a `glyexp::experiment()`.

### Minor improvements

- Remove the `parallel` argument from `add_glycan_descriptions()`,
  `add_struct_descriptions()`, and `add_comp_descriptions()`. We found
  it not very useful on a regular basis.
- Update the vignette to reflect the new functions above.

### Bug fixes

- Fix a bug in
  [`get_motif_structure()`](https://glycoverse.github.io/glymotif/dev/reference/get_motif_structure.md),
  where the order of the results was not consistent with the order of
  the input motifs. This caused unexpected results in a wide range of
  functions including
  [`have_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  and the new `add_motifs_lgl()` and `add_motifs_int()` functions, when
  using motif names as input. Alone with
  [`get_motif_structure()`](https://glycoverse.github.io/glymotif/dev/reference/get_motif_structure.md),
  similar bugs in
  [`get_motif_alignment()`](https://glycoverse.github.io/glymotif/dev/reference/get_motif_structure.md)
  and `get_motif_aglycon()` are also fixed.

## glymotif 0.2.1

### Minor improvements

- [`have_motif()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`have_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motif()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  and
  [`count_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md)
  now support multiple substituents in the motif, to align with the
  updates in `glyrepr` v0.5.0.

## glymotif 0.2.0

### Bug fixes

- Fixed monosaccharide type matching logic in
  [`have_motif()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`have_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/have_motif.md),
  [`count_motif()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  and
  [`count_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md).
  - Generic glycans can no longer cause errors when compared with
    concrete motifs
  - Concrete glycans now properly match generic motifs (converted to
    generic first)
  - Generic glycans correctly return FALSE when compared with concrete
    motifs
  - This resolves incorrect results in mixed-type motif matrices

### Breaking changes

- Note: While technically backward compatible in API, the behavior
  change in monosaccharide type matching may affect code that depended
  on the previous (incorrect) error-throwing or wrong-result behavior.
