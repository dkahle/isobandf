
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# isobandf <img src="man/figures/logo.png" align="right" height="139" alt="isobandf hex logo" />

<!-- badges: start -->

[![R-CMD-check](https://github.com/dkahle/isobandf/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/dkahle/isobandf/actions/workflows/R-CMD-check.yaml)
[![Test
coverage](https://img.shields.io/endpoint?url=https://www.kahle.io/isobandf/coverage/badge.json)](https://www.kahle.io/isobandf/coverage/)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![pkgdown](https://github.com/dkahle/isobandf/actions/workflows/pkgdown.yaml/badge.svg?branch=main)](https://github.com/dkahle/isobandf/actions/workflows/pkgdown.yaml)
[![License:
MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://opensource.org/license/mit)
<!-- badges: end -->

Give **isobandf** a function, a rectangle and the levels you want to
draw. It returns the same named lists of paths and rings used by
[**isoband**](https://isoband.r-lib.org/reference/isobands.html). The
default search concentrates evaluations near the contours.

Start with the [package
overview](https://www.kahle.io/isobandf/articles/overview.html), watch
the [quadtree animation](https://www.kahle.io/isobandf/) or browse the
[function reference](https://www.kahle.io/isobandf/reference/).

``` r
library(isobandf)

peaks <- function(x, y) {
  exp(-((x - 0.33)^2 / 0.023 + (y - 0.62)^2 / 0.057)) +
    0.85 * exp(-((x - 0.68)^2 / 0.046 + (y - 0.38)^2 / 0.025))
}

cuts <- c(0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.7, 0.8, 0.9, Inf)
bands <- isobands_f(peaks, 0:1, 0:1, head(cuts, -1), tail(cuts, -1))
curves <- isolines_f(peaks, 0:1, 0:1, c(0.3, 0.6, 0.8),
                     min_depth = 3, max_depth = 6, track = TRUE)
samples <- evaluations(curves)
```

<img src="man/figures/README-search-1.png" alt="Filled bands around two peaks and a sample map showing early and late evaluations concentrated near three contour levels." width="100%" />

The three contour levels took 1220 sample locations in 7 calls to
`peaks()`. A full grid at the same spacing uses 4225 locations. `order`
records the input order within and across calls. Points with the same
`batch` went into one vectorized call.

``` r
head(samples, 4)
#>   order batch     x y        value    stage depth
#> 1     1     1 0.000 0 1.046236e-05 discover     3
#> 2     2     1 0.125 0 1.927736e-04 discover     3
#> 3     3     1 0.250 0 9.392755e-04 discover     3
#> 4     4     1 0.375 0 1.427676e-03 discover     3
table(samples$stage, samples$depth)
#>
#>               3   4   5   6
#>   discover   81   0   0   0
#>   subdivide   0 100 294 737
#>   trace       0   0   0   8
```

## Use the geometry

Each list element contains `x`, `y` and an integer `id` for each path or
ring. Band intervals include the lower endpoint and exclude the upper
endpoint. The objects work with the drawing and spatial conversion tools
in **isoband**.

``` r
library(grid)
grid.newpage()
grid.draw(isoband::isobands_grob(
  bands, gp = gpar(fill = hcl.colors(length(bands), "Teal"), col = NA)
))
grid.draw(isoband::isolines_grob(curves))
polygons <- isoband::iso_to_sfg(bands)
```

## Choose a method

| `method` | How it works | When to try it |
|:---|:---|:---|
| `"quadtree"` | Subdivide cells that cross a level and follow each crossing into neighboring cells | Start here for a costly function |
| `"trace"` | Locate seed edges by bisection and follow connected cells | Minimize locations when calls are cheap |
| `"grid"` | Sample a rectangular grid and join crossings with marching squares | Compare against a reference or batch a fast function |
| `"triangles"` | Split regular cells along alternating diagonals | Use a piecewise linear surface |
| `"surface_nets"` | Join the mean crossing positions inside adjacent cells | Explore a simple dual construction |
| `"dual"` | Fit vertices using estimated normals at edge crossings | Preserve sharp corners |
| `"project"` | Insert off-grid points by solving along chord normals | Resolve curvature on smooth contours |

For adaptive methods, increase `min_depth` to discover smaller
components and `max_depth` to resolve their shape. A loop lying entirely
between samples can go undetected. If you know a Lipschitz bound for the
function, supply `lipschitz` to help the quadtree find such loops. Use
`n = c(nx, ny)` for grid and triangle sampling. Increase `refine` to
bisect crossed edges before interpolation.

``` r
box_field <- function(x, y) pmax(abs(x) - 0.73, abs(y) - 0.64)
lim <- c(-1, 1)
box_curve <- isolines_f(box_field, lim, lim, method = "dual", max_depth = 4)
```

<img src="man/figures/README-corners-1.png" alt="A magnified rectangle corner. Marching squares cuts off the tip, surface nets rounds it and dual contouring recovers the corner." width="100%" />

The orange line marks the true corner. All three reconstructions above
use the same coarse cells and eight bisections per crossed edge. The
[methods vignette](https://www.kahle.io/isobandf/articles/methods.html)
illustrates how each algorithm works. The [timing
vignette](https://www.kahle.io/isobandf/articles/timing.html) uses
**bench** to compare time, evaluation counts, memory and geometric error
on smooth curves, cusps, crossings and touching disks.

## Test cusps, crossings and tangencies

`singular_contours()` supplies eight functions with known singular
points and reference paths. Move a cusp halfway between two sampling
rows and measure how far the returned curve stops short of the tip.

``` r
case <- singular_contours(offset = c(0, 1/32))$cusp
path <- isolines_f(case$f, case$xlim, case$ylim, method = "quadtree",
                   min_depth = 3, max_depth = 5)[[1]]
min(path$x) - case$singularity[1]
#> [1] 0.1513158
```

The [singularities
vignette](https://www.kahle.io/isobandf/articles/singularities.html)
compares all seven methods. It shows how a path can reach a crossing
exactly and turn onto a different branch, and how a small shift can join
two tangent disks.

## Function inputs

By default, `f(x, y)` receives paired vectors. Use `input = "scalar"`
for one pair per call. Use `input = "point"` for a single vector
`c(x, y)` or `input = "data.frame"` for a batch with columns `x` and
`y`.

``` r
isolines_f(function(v) sum(v^2) - 1, lim, lim, input = "point") |> names()
#> [1] "0"
isolines_f(function(d) with(d, x^2 - y), lim, lim, input = "data.frame") |> names()
#> [1] "0"
```

Pass extra arguments to `f` through `...`. Use a deterministic function
whose values are independent of batch size. Non-finite values mask cells
that touch them. For a binary classifier, return a logical vector and
use level `0.5`. Multiclass labels need a separate indicator for each
class.

## How the results are checked

The tests compare the results with established contouring software on
random surfaces. The surfaces include plateaus, missing values and
samples exactly on a level, in windows with different units and
distances from zero.

The main comparison is with **isoband**. When `"quadtree"` or `"trace"`
searches every cell, its lines and filled regions must match those of
**isoband** edge for edge. When either starts from a coarse mesh, each
piece it finds must still be a complete piece of the **isoband** result.

| Reference | What must agree with it |
|:---|:---|
| **isoband** | Lines and regions from `"quadtree"` and `"trace"`, and the areas of the polygons built by `iso_to_sfg()` |
| `contourLines()` in base R | Lines from `"triangles"` and from `decider = "asymptotic"` |
| **contourpy** and **matplotlib** in Python | Lines and regions from `"quadtree"` and `"triangles"` |
| Direct calculation in R, one cell at a time | Lines and regions from `"grid"`, `"triangles"`, `"surface_nets"`, `"dual"` and `"project"` |
| Known curves and areas | Circles, corners, cusps, crossings and tangent disks |

The tests use 40 surfaces per comparison by default and 1,000 on GitHub,
where R CMD check runs on Linux, macOS and Windows. After changing the
C++ code, try more surfaces with

``` r
Sys.setenv(ISOBANDF_SEEDS = "1:1000")
testthat::test_local(filter = "reference")
```

To include the Python comparison, set `ISOBANDF_PYTHON` to the path of a
Python interpreter with **contourpy** and **matplotlib** installed. A
failed comparison lists the seeds of the surfaces that differ.

These tests check how the package turns samples into contours. They
cannot tell you whether your mesh is fine enough to find every piece of
a contour.

## Installation and development

Install the development version from GitHub with **pak**.

``` r
pak::pak("dkahle/isobandf")
```

From the package directory with an R toolchain installed, run

``` sh
R CMD INSTALL .
```

**isoband** and **cpp11** are required. Generated R and C++ registration
files are included. For development with `devtools::load_all()`, also
install **decor**. If you edit the native interface, run
`cpp11::cpp_register()`. Regenerate the help files with
`roxygen2::roxygenise()` and run `testthat::test_local()`.

To build the documentation site and open the vignettes from its
navigation bar, run `pkgdown::build_site()` from the package directory.

## Related projects

Use **isobandf** when you have a function and want reusable contour
paths or polygons. The packages below cover related tasks, from choosing
where to evaluate a function to drawing the result.

### Contours from sampled values

- [**isoband**](https://isoband.r-lib.org/) computes lines and bands
  from a rectangular grid. **isobandf** uses the same output format.
  With the default controls, `method = "grid"` normally calls
  **isoband** and handles sensitive saddle decisions, overflow and
  pinched masks itself.
- [**excursions**](https://cran.r-project.org/web/packages/excursions/refman/excursions.html#topic+tricontourmap)
  provides `tricontourmap()` for values sampled at the vertices of a
  triangular mesh. It returns contour lines and the regions between
  them.

### Adaptive searches for level sets

- [**levelSets**](https://cran.r-project.org/web/packages/levelSets/refman/levelSets.html#topic+bdrySearch)
  explores the region where a function meets or exceeds a threshold.
  `bdrySearch()` adapts the starting points of successive rays and
  returns the segments of those rays that lie inside the region.
- [**KrigInv**](https://cran.r-project.org/web/packages/KrigInv/refman/KrigInv.html#topic+EGI)
  helps locate level sets when function evaluations are expensive.
  `EGI()` updates a kriging model to choose where to sample next.

### Plotting functions and data

- [**ContourFunctions**](https://cran.r-project.org/web/packages/ContourFunctions/refman/ContourFunctions.html#topic+cf_func)
  draws contour plots from a function, a grid or scattered observations.
  `cf_func()` and `gcf_func()` evaluate a function on a grid for base
  graphics and **ggplot2**, respectively.
- [**pracma**](https://cran.r-project.org/web/packages/pracma/refman/pracma.html#topic+ezcontour)
  provides `ezcontour()` for plotting a function that takes one point
  `c(x, y)` at a time, like `input = "point"` in **isobandf**.
- [**ggformula**](https://cran.r-project.org/web/packages/ggformula/refman/ggformula.html#topic+gf_function_contour)
  provides `gf_function_contour()` to draw contour lines from a
  vectorized `f(x, y)` on a regular grid.
- [**ggfunction**](https://github.com/dusty-turner/ggfunction) draws
  functions directly in **ggplot2**, including contour lines and filled
  contours of bivariate functions.
- [**ggdensity**](https://jamesotto852.github.io/ggdensity/) draws
  highest-density regions containing a chosen probability, using either
  observed data or a supplied density function.
- [**ggclassify**](https://github.com/nathaniel-morgan/ggclassify) plots
  classification regions and their decision boundaries in **ggplot2**.

## Acknowledgments

This work was supported in part by a grant of access to OpenAI models
through the ChatGPT for Academic Researchers program. We worked with
GPT-6.3 Astra (OpenAI) and Claude Opus 5.6 (Anthropic) to develop and
test the package.
