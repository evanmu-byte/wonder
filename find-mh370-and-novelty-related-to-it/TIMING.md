# Does low speed add information beyond the ship's daily route?

**In this historical comparison, the slow hours were less useful than expected.** At a 10 km radius, 84.10% of the selected area inside the evaluation masks fell in the 2018 shaded core. Shifting the slow-hour labels within each day and matching the same selected area gave 87.04% on average. The comparison is descriptive. It tests alignment with broad map shading, never actual detection or AUV presence.

## Why this check matters

Connecting the endpoints of fast hours paints longer lines. The [initial control](CONTROLS.md) could favour transit simply because it covers more distance. Here each hour contributes **one point**, initially its midpoint. Each day retains its vessel route, point count and exact number of slow hours. This also addresses repeated positions during waiting periods.

- Keep complete UTC days with 24 consecutive one-hour segments in the region, including both speeds. At 5 knots this gives 98 days, 2,352 hours and 1,607 slow hours. The hourly labels use displacement below 5 knots. Incomplete and uniform-speed days are excluded, so this is a conditional comparison.
- In each replicate, rotate the speed labels by a uniformly selected integer from 0 through 23 separately for each day. That preserves clustering in cyclic time while breaking alignment with particular positions. All four sites share the same rotations. The generator is seeded xorshift32, seed 120626. A circular shift joins the end to the start of each day, an artificial boundary. Neither time exchangeability nor independence between sites is assumed for inference.
- Use the same four map cores and nearby comparison rings as the held-out control. In each 500 m grid cell, ask whether at least one selected hourly point is within the test radius. Compute metrics per site first and average them equally. Overlapping rings and different site sizes make this different from a pooled estimate.
- Contrast is the selected fraction of the core minus the selected fraction of the ring. Precision here is selected core area divided by selected core plus selected ring area. It is conditional on the evaluation masks. The ring is a geographic comparison, not guaranteed unsurveyed water.
- For each rotation and each site, also match the actual selected area by varying radius in 0.5 km steps through 24 km. Linearly interpolate the two bracketing totals and their core areas. The match can use the mask geometry and target area but cannot optimise the core fraction. Record unmatched draws as missing. All 999 match in the baseline. In the sensitivity runs some 20 km cases reach the radius cap, so use the reported sample counts.

| Radius km | Actual contrast | Rotated mean | Actual precision | Rotated precision at equal area |
|---:|---:|---:|---:|---:|
| 2.5 | .088 | .110 | 90.71% | 92.27% |
| 5 | .199 | .266 | 87.88% | 90.64% |
| 10 | .380 | .465 | 84.10% | 87.04% |
| 15 | .459 | .499 | 80.04% | 82.09% |
| 20 | .441 | .453 | 75.86% | 76.77% |

At 10 km the rotations selected 19.1% more area on average before area matching. Actual minus area-matched precision by site was **−3.00, −1.16, +0.83 and −8.45 percentage points**. Site 4 drives much of the effect. The third site goes in the opposite direction. Both findings argue against treating low speed as a universal search indicator. This test cannot tell whether AUVs operated during individual slow or fast hours. Neither random shifts nor alternate speed rules should be used as sonar maps.

## Sensitivity and reproduction

The mean 10 km deficit ranged from 2.01 to 4.01 percentage points across the scenarios below. Halving the radius step changed the baseline deficit from 2.947 to 2.953 points. The 10 km comparison is illustrative, chosen after exploring multiple radii. The stored quantiles describe rotations, not uncertainty intervals for a population.

Run `python3 survey.py && node timing.mjs` for 9,999 rotations per configuration and [contrast summaries](results/timing.json). For precision use `node precision.mjs 0` for the [baseline](results/precision-0.json), or the following loop. Allow tens of minutes. The first 999 rotations are shared with the contrast analysis. Index 0 in the site field represents the equal-site mean.

```sh
for i in 0 1 2 3 4 5 6 7 8 9 10
do
  node precision.mjs "$i"
done
```

| File index | Change from baseline |
|---|---|
| 0 | 500 m grid, 3 km guard, 20 km outer edge, 5 knots, midpoint |
| 1 | 250 m grid |
| 2, 3 | Start or end of hour |
| 4, 5 | 3 or 8 knots |
| 6, 7 | 1 or 5 km guard |
| 8, 9 | 10 or 40 km outer edge |
| 10 | 0.25 km radius steps for area matching |

See [input credits](README.md), [control masks](CONTROLS.md), [label rotations](timing.mjs) and [area matching](precision.mjs).
