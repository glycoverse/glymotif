# Order motifs by containment and partition their occurrences

`motif_dag()` constructs a directed acyclic graph from the measured
structures alone. `motif_parts()` partitions every occurrence using its
immediate children. No abundances or sample annotations are needed.

## Usage

``` r
motif_dag(glycans, motifs, ..., alignments = NULL, ignore_linkages = FALSE)

motif_parts(dag)
```

## Arguments

- glycans:

  One of:

  - A
    [`glyrepr::glycan_structure()`](https://glycoverse.github.io/glyrepr/reference/glycan_structure.html)
    vector.

  - A glycan structure string vector. All formats supported by
    [`glyparse::auto_parse()`](https://glycoverse.github.io/glyparse/reference/auto_parse.html)
    are accepted, including IUPAC-condensed, WURCS, GlycoCT, and others.

- motifs:

  Motif names, structure strings or parsed structures as in
  [`count_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/count_motif.md),
  or a specification from
  [`dynamic_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/dynamic_motifs.md),
  [`branch_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/branch_motifs.md)
  or
  [`db_motifs()`](https://glycoverse.github.io/glymotif/dev/reference/db_motifs.md).

- ...:

  These dots must be empty and are used only to force optional arguments
  to be supplied by name.

- alignments:

  A character vector specifying alignment types for each motif. Can be a
  single value (applied to all motifs) or a vector of the same length as
  motifs.

- ignore_linkages:

  A logical value. If `TRUE`, linkages will be ignored in the
  comparison. Default is `FALSE`.

- dag:

  A result of `motif_dag()`.

## Value

`motif_dag()` returns a list of class `motif_dag`.

- `nodes` contains motif IDs, parsed definitions, alignment, degree
  masks and the number of carrying input rows.

- `edges` has columns `parent` and `child` for immediate containment.

- `counts` is a glycan-by-motif matrix. `occurrences` contains the
  corresponding unique node sets, indexed by motif then glycan.

- `glycans` and `ignore_linkages` record the input structures and
  settings. `mono_type` summarizes the input residues (concrete, generic
  or mixed). `topology_only` indicates that linkage and anomer
  constraints are absent.

`motif_parts()` returns a list with `parts` (IDs, parent, context label,
child ID vectors and own indicator), `counts` (glycans by part) and
`occurrences` (one row per occurrence with the 1-based glycan index,
node set and part ID). Use the child vectors for programmatic access.
Part IDs escape delimiters and are independent of the input order.

## Details

An edge points from the general motif (parent) to the more specific
motif (child). The parent must match the child structure under strict
matching, including substituents, alditols and alignment. A terminal or
core constraint must also be guaranteed by the child's alignment. A
whole parent requires a whole child. Every measured carrier of the child
must carry the parent. The child may occur more often than its parent on
a carrier.

Unobserved motifs are isolated. Mutually matching, equivalent
definitions are peers. Motifs are ordered by ID (radix order) before
transitive reduction. Use unique names for stable labels. Otherwise the
input strings or resolved specification labels serve as IDs. Named
copies of the same structure can have different alignments.

Glycans must have a fixed topology. Generic residues such as `Hex` and
`HexNAc` are supported when all motifs use generic residues. In this
case a `Hex` match makes no claim about which hexose is present.
Concrete glycans can also be queried with generic patterns. For topology
alone, set `ignore_linkages = TRUE` or use fully unlinked patterns such
as `Hex(??-?)HexNAc(??-`. Linkage-specific queries require resolved
internal linkages. An open reducing end is allowed when resolving its
anomer would not introduce a match. Missing structures, floating groups
and ambiguous substituent positions cause errors even in topology mode.
Branch specifications retain the artificial core for matching and omit
it from occurrence node sets.

A context is the set of immediate children having at least one
occurrence containing **all** nodes of this parent occurrence on this
glycan. Multiple embeddings covering the same node set count once. A
joint context counts once even if several children cover it. The empty
set is the own part. Every motif, including leaves, has an own column
(possibly all zero). Other contexts are stored only when observed.
Counting is specific to the supplied vocabulary. Pairwise structural
matching and graph storage can grow quadratically with the number of
observed motifs.

## References

Zhao and Bojar, Carbohydrate Research, 110179.
[doi:10.1016/j.carres.2026.110179](https://doi.org/10.1016/j.carres.2026.110179)
.

## Examples

``` r
glycans <- c(
  "Gal(b1-4)GlcNAc",
  "Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc"
)
motifs <- c(
  LacNAc = "Gal(b1-4)GlcNAc",
  sialyl = "Neu5Ac(a2-3)Gal(b1-4)GlcNAc",
  LewisX = "Gal(b1-4)[Fuc(a1-3)]GlcNAc"
)
dag <- motif_dag(glycans, motifs)
dag$edges
#> # A tibble: 2 × 2
#>   parent child 
#>   <chr>  <chr> 
#> 1 LacNAc LewisX
#> 2 LacNAc sialyl
parts <- motif_parts(dag)
parts$occurrences
#> # A tibble: 4 × 4
#>   glycan_index nodes     parent part_id                
#>          <int> <list>    <chr>  <chr>                  
#> 1            1 <int [2]> LacNAc LacNAc:own             
#> 2            2 <int [2]> LacNAc LacNAc:in:LewisX&sialyl
#> 3            2 <int [3]> LewisX LewisX:own             
#> 4            2 <int [3]> sialyl sialyl:own             
rowSums(parts$counts[, parts$parts$parent == "LacNAc", drop = FALSE])
#>                        Gal(b1-4)GlcNAc Neu5Ac(a2-3)Gal(b1-4)[Fuc(a1-3)]GlcNAc 
#>                                      1                                      1 

# Generic topology with two occurrences on different arms
g <- "NeuAc(??-?)Hex(??-?)HexNAc(??-?)[Hex(??-?)HexNAc(??-?)]Hex(??-"
m <- c(HN = "Hex(??-?)HexNAc(??-", SHN = "NeuAc(??-?)Hex(??-?)HexNAc(??-")
motif_parts(motif_dag(g, m, ignore_linkages = TRUE))$counts
#>                                                                HN:in:SHN HN:own
#> NeuAc(??-?)Hex(??-?)HexNAc(??-?)[Hex(??-?)HexNAc(??-?)]Hex(??-         1      1
#>                                                                SHN:own
#> NeuAc(??-?)Hex(??-?)HexNAc(??-?)[Hex(??-?)HexNAc(??-?)]Hex(??-       1
```
