# Contours of bivariate functions

Give **isobandf** a function of two variables, a rectangular window and the
levels you want to draw. It returns paths and polygons you can use directly
with [isoband](https://isoband.r-lib.org/).

<div class="guide-links">
<a href="articles/methods.html"><strong>Choosing a method</strong><span>See how seven algorithms sample a function and trace its contours.</span></a>
<a href="articles/singularities.html"><strong>Singularities</strong><span>Compare how each method handles cusps, crossings and tangencies.</span></a>
<a href="articles/timing.html"><strong>Timing the methods</strong><span>Compare elapsed times for vectorized, expensive and scalar functions.</span></a>
</div>

![Filled bands around two peaks and the locations sampled to find three contour levels, colored from early to late.](man/figures/README-search-1.png)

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
