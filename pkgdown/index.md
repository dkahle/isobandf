# Contours of bivariate functions

Give **isobandf** a function of two variables, a rectangular window and the
levels you want to draw. It returns paths and polygons you can use directly
with [isoband](https://isoband.r-lib.org/).

<div id="search-fallback">

![Filled bands around two peaks and the locations sampled to find three contour levels, colored from early to late.](man/figures/README-search-1.png)

</div>

```{=html}
<figure id="quadtree" hidden aria-label="Quadtree search animation">
  <div class="search-plots">
    <div>
      <div class="search-title">Function <span class="field-key">0 <i></i> 1</span></div>
      <div class="search-field">
        <img src="quadtree/field.png" width="768" height="768" alt="A taller peak at the upper left and a lower peak at the lower right.">
        <canvas width="960" height="960" aria-hidden="true"></canvas>
      </div>
    </div>
    <div>
      <div class="search-title">Quadtree <span id="sample-count"></span></div>
      <canvas width="960" height="960" role="img" aria-label="Samples start on a regular grid and cluster along the contours."></canvas>
    </div>
  </div>
  <div class="search-controls">
    <button type="button" class="btn btn-sm btn-primary"></button>
    <input type="range" min="0" step="1" value="0" aria-label="Quadtree search progress">
    <span id="search-stage"></span>
  </div>
  <figcaption>
    The quadtree starts with a coarse grid and subdivides cells that cross
    levels 0.3, 0.6 or 0.8. Orange dots replay the sample order within each
    call. Watch the gap in the white contour above the taller peak close
    as the search follows the curve.
  </figcaption>
</figure>
<script defer src="quadtree/search.js"></script>
<script defer src="quadtree/replay.js"></script>
```

<details>
<summary>Reproduce the quadtree search in R</summary>

```r
library(isobandf)

peaks <- function(x, y) {
  exp(-((x - 0.33)^2 / 0.023 + (y - 0.62)^2 / 0.057)) +
    0.85 * exp(-((x - 0.68)^2 / 0.046 + (y - 0.38)^2 / 0.025))
}

curves <- isolines_f(peaks, 0:1, 0:1, c(0.3, 0.6, 0.8),
                     method = "quadtree", min_depth = 3, max_depth = 6,
                     track = TRUE)
samples <- evaluations(curves)
table(samples$batch, samples$stage)
```

The search uses 1,220 locations in seven vectorized calls. A full grid at
the same spacing uses 4,225 locations. The heatmap is drawn separately.
The white lines preview the curves using only samples already collected.
The final lines come directly from `curves`.

</details>

<div class="guide-links">
<a href="articles/overview.html"><strong>Package overview</strong><span>Read paths, rings and evaluation logs, then draw the results with isoband.</span></a>
<a href="articles/methods.html"><strong>Choosing a method</strong><span>See how seven algorithms sample a function and trace its contours.</span></a>
<a href="articles/singularities.html"><strong>Singularities</strong><span>Compare how each method handles cusps, crossings and tangencies.</span></a>
<a href="articles/timing.html"><strong>Speed, memory and accuracy</strong><span>Measure the time, samples and memory needed for a given level of detail.</span></a>
</div>

## Installation

Install the development version from GitHub with **pak**.

```r
pak::pak("dkahle/isobandf")
```

## Trace a level curve

The default quadtree search starts with a coarse grid and samples more
densely near each requested level. Set `track = TRUE` to see where the
function was evaluated and in what order.

```r
library(isobandf)

f <- function(x, y) x^2 + y^2
lim <- c(-1, 1)
curves <- isolines_f(f, lim, lim, c(0.20, 0.45), track = TRUE)
head(evaluations(curves))
```

## Fill the region between curves

Use the same two levels to make a ring. The lower bound belongs to the
region and the upper bound is excluded.

```r
ring <- isobands_f(f, lim, lim, levels_low = 0.20, levels_high = 0.45)
isoband::iso_to_sfg(ring)
```

The [function reference](reference/index.html) describes the sampling
controls, input formats and output objects.
