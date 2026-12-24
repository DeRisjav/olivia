# Figures

`olivia plot config.yaml` makes every figure of a run. Each figure is written as PDF and PNG (250 dpi) into the run
folder. All figures are made by [`src/olivia/plotting.py`](../src/olivia/plotting.py): `olivia plot` (and
`olivia campaign analyse --figures`) call `plotting.all_figures(model, chain, outdir, tag)`, which decides which
figures apply to the run and makes them.

The examples below come from the fits in [examples.md](examples.md), where each figure is discussed for its system.

## The figures at a glance

| file | function | made when | content |
|---|---|---|---|
| `<tag>_sky_orbit` | `sky_orbit` | astrometry is used | reflex orbit of the star on the sky, with the DR4 transits |
| `<tag>_along_scan` | `along_scan` | astrometry is used | along-scan data and residuals, one panel per mission |
| `<tag>_rv` | `rv_timeseries` | RVs are used | RVs with the MAP model, posterior draws and residuals |
| `<tag>_rv_phased` | `rv_phased` | RVs are used | RVs folded on each companion's period, the other companions removed, all companions side by side |
| `<tag>_rv_phased_companion<k>` | `rv_phased(..., only=k)` | RVs are used, 2 or more companions | the same for one companion, as a separate figure |
| `<tag>_corner`, `<tag>_corner_companion<k>` | `corner_plots` | for each astrometric companion | posterior of the host mass, companion mass and orbital elements |
| `<tag>_hgca` | `hgca_pm` | an HGCA file is given | the three HGCA proper motions with the posterior prediction |
| `<tag>_interaction` | `interaction_signal` | N-body fits with 2 or more companions | N-body minus Keplerian RV for the same elements |
| `<tag>_resonance` | `dynamics.figure` | after `olivia dynamics` | resonant and apsidal angles, period ratio and eccentricities over time |

With one companion, the per-companion files have no suffix (`<tag>_corner`). With several, they are numbered by
period: `_companion1` is the innermost.

## Sky orbit

![HD 125612 sky orbit](images/examples/HD125612_sky_orbit.png)

The reflex motion of the star's photocenter on the sky, in mas relative to the barycenter (+).

* **Colored curves**: posterior draws, colored by the companion mass. With several companions, the color is the
  mass of the outermost companion with an astrometric orbit, and the color bar says which one.
* **Black curve**: the MAP orbit.
* **Teal points**: the Gaia DR4 transits. Each transit measures the position only along the scan direction, so
  each point is drawn at the model position of its epoch and moved along its scan direction by its residual. The
  short segments are the ±1σ along-scan errors.
* **Time span**: with one companion the curves cover one full period from the first DR4 epoch. With several
  companions they cover the DR4 window plus 200 days on each side.

The curves are computed with `model._offsets`, the same function the likelihood uses, scaled by the parallax of
each sample. Hipparcos data are used in the fit but are never drawn in this figure.

Options (in the `plot:` block of the config):

| key | default | meaning |
|---|---|---|
| `sky_draws` | `true` | draw the posterior draws (otherwise only the MAP orbit) |
| `sky_orbit_label` | `MAP Orbit` | legend label of the black curve |
| `sky_barycenter_in_legend` | `true` | list the barycenter marker in the legend |
| `sky_cmap` | `magma` | color map of the posterior draws. It also sets the colors of the corner plots |
| `sky_cmap_range` | `[0.15, 0.9]` | part of the color map that is used (avoids the nearly black and nearly white ends) |
| `sky_gaia_color` | `teal` | color of the DR4 points |

## Along-scan data

![HD 111232 along-scan data](images/examples/HD111232_along_scan.png)

One column per mission (Gaia DR4 on the left, Hipparcos on the right). The upper panels show the along-scan data
after subtracting the best 5-parameter model (position, parallax, proper motion): what remains is the orbit signal
plus noise. Black dots are the orbit model at each epoch. The lower panels show the residuals after subtracting the
orbit too. The χ² and the number of measurements N are in the panel titles.

How to read it:

* The orbit signal should be visible as structure in the upper panel that the black dots follow.
* The residuals should scatter around zero with no trend.
* χ² close to N means the errors are right. χ² much larger than N means either a missing signal or
  underestimated errors (for bright stars in DR4, the latter is common). Try `model.gaia.fit_jitter: true`.

## RV time series

![HD 111232 RV time series](images/examples/HD111232_rv.png)

All RVs with their instrument offsets removed, the MAP model (black) and 50 posterior draws (gray). The residuals
(O-C) are below, and the RMS of the residuals is in the title. Each instrument has its own color and marker. The
error bars are the measurement errors, without the fitted jitter.

## Phased RVs

![HD 125612 phased RVs](images/examples/HD125612_rv_phased.png)

One panel per companion (and, with several companions, also one file per companion): the RVs minus the model of all other companions, folded on that companion's period, with
phase 0 at periastron. The title of each panel gives the MAP period and semi-amplitude. Gaps in phase show at once
which parts of an orbit are measured and which are an extrapolation of the model.

## Corner plots

![HD 111232 b corner plot](images/examples/HD111232_corner_b.png)

One corner plot per astrometric companion, with the host mass M_pri, the companion mass M_sec, the semi-major axis
a, the period P, the eccentricity e, the argument of periastron ω, the inclination i and the longitude of the
ascending node Ω (in the Gaia NSS convention). Dashed lines mark the 16th, 50th and 84th percentiles, and the
median with its 1σ interval is written above each column.

RV-only companions get no corner plot: their inclination and node are not fitted, and their mass would be M sin i.
Their posterior is in the table of `olivia summary`.

How they are drawn: raw 1D and 2D histograms (`plot.corner_bins` bins) with smooth contours at the 1σ and 2σ
levels (a Gaussian filter of `plot.corner_contour_smooth` bins). Samples outside the outer contour are drawn as
rasterized points, at most `plot.corner_max_points` of them, so memory use and PDF size stay small.

**Colors.** The density map and the lines are taken from the color map of the sky orbit (`plot.sky_cmap`, default
`magma`, restricted to `plot.sky_cmap_range`), so all figures of a run share one warm palette. The density runs from
white through the light end of the map to its dark end, and the histograms, percentile lines and outer points use a
color from the middle of the map. This is done by `corner_colors(model)`. The example figures in this
documentation were made with an earlier version that used blue shades.

## HGCA proper motions

The three HGCA proper motions (Hipparcos, Gaia-Hipparcos long-baseline, Gaia) as data points with error bars,
together with the distribution predicted by the posterior. It is made whenever an HGCA file is available, for both
`hgca.mode: check` and `hgca.mode: likelihood`. In `check` mode, it is a consistency test of the orbit: the prediction
should agree with the measurements.

## Style

`style()` sets the global look:

* a Helvetica-like font (the first available of TeX Gyre Heros, Helvetica, Arial, Liberation Sans, Nimbus Sans,
  else DejaVu Sans);
* framed axes with inward ticks on all sides and a light grid;
* Okabe-Ito instrument colors (`PALETTE`), each paired with its own marker (`MARKERS`), so that identity never
  depends on color alone;
* the `plasma` color map for masses in the RV and HGCA figures (`CMAP`) and `magma` for the sky orbit and the corner
  plots (`plot.sky_cmap`);
* Gaia points in vermillion (`GAIA_C`), or teal on the sky orbit (`plot.sky_gaia_color`);
* all text in Title Case;
* figure sizes in A&A column widths (`AA_ONE` = 88 mm, `AA_TWO` = 180 mm).

## Adding a figure

1. Write a function `my_figure(model, c, best, path)` in `plotting.py` that builds the figure with the helpers
   (`_theta`, `_g`, `_offsets_mas`, `_draws`, `_colorbar`) and ends with `return _save(fig, path)`.
2. Call it from `all_figures` under the right condition (for example `if model.has_ast:`).
3. Run `olivia plot` on a finished run and look at the result.
4. Add it to the table at the top of this page.
