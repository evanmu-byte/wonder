# MH370 | Later survey overlap audit

**[February mission-record lookup](RECORDS.md)** — A 2.50 km² map intersection for 26 February 2025, with a [GeoJSON filter](results/records.geojson) and sensitivity tests.

**[Speed and timing control](TIMING.md)** — At 10 km, selecting slow hours performed worse than shifting the labels along each day's route, even at equal area.

**[2018 held-out controls](CONTROLS.md)** — Small ship buffers miss most mapped shading.

**[Satellite time check](LIGHTS.md)** — Four January lights align within 0.27 km. The fifth misses by 62.33 km.

**[December follow-up and independent R4 check](DECEMBER.md)** — Five reports on two December dates fall inside gap 24. The analysis below concerns the earlier search only.

**A ship track cannot establish which seabed was searched.** The [Malaysian AAIB update of 8 March 2026](https://www.mot.gov.my/en/Kenyataan%20Media/Year%202026/MH370%20Search%20Operation%202025-2026%20-%20Update%20to%20Families.pdf) assigns about 7,571 km² to 25–28 March 2025 and 31 December 2025–23 January 2026. It explicitly treats earlier work separately. A public [ship footprint](https://github.com/lilani-dk/mh370-open-search-map/blob/21332fff9d489c4958d5f2eee396028cc135aa17/layers/oi-2025-ship.geojson) matches approximately that area using dates going back to February 2025. Check the dates before using that footprint as an exclusion.

## Reproduce

For a quick **offline** consistency check of the checked-in tables, run `node verify.mjs` from this directory. Node.js 20+ is sufficient. This reads only published outputs. It checks arithmetic, geometry closure, calendar counts and reported comparisons.

For **fresh calculations** start with `python3 survey.py && node test.mjs`. Then use the commands in each linked note. [Wonder submission records](wonder-results.json) include four independent rerun commands, each starting from a fresh clone at the analysis commit. They are data for review and do not contact the challenge server.

For the point-based baseline and 2018 overlap check, run `python3 audit.py` with stock Python 3.10+ and internet on first use. Allow a few minutes and approximately 1 GB of free RAM. Files are downloaded at fixed revisions and checked against SHA256SUMS. CAPTION wrappers are read as JSON data only. The script writes CSV tables in results/. The CSV baseline is regenerated locally. The checked-in JSON tables are from the separate JavaScript calculations. Distances are kilometres and areas are square kilometres. 

## Where the calendar changes the interpretation

Only two gap shapes intersect the published 2025–26 proxy. The table gives their bounding boxes, not search targets. The last column measures the nearest slow line during official dates. These shapes include open bays.

| ID | Longitude E | Latitude S | Proxy intersection km² | Of which outside 2018 shading km² | Official-window distance km |
|---|---|---|---:|---:|---:|
| 1 | 92.630–93.310 | 34.3425–34.8575 | 47.97 | 15.95 | 80.03 |
| 3 | 93.2075–93.380 | 34.425–34.545 | 13.48 | 8.64 | 69.90 |

**Look up February 2025 mission records for these shapes.** Slow lines crossed gap 1 on 26 February and gap 3 on 24 February, among other possible dates. The 7,571 km² announcement cannot substantiate coverage here. Early work was real and may have covered either area. Neither these 24.59 km² nor the full 61.45 km² can be added to an unsearched-area total.

### Track reconstruction

After `python3 survey.py`, use Node.js 20+ with no packages. Run `node test.mjs && node segments.mjs && node bounds.mjs`. The segment sweep takes several minutes. I used an independent JS implementation of the [published speed rule](https://github.com/lilani-dk/mh370-open-search-map/blob/21332fff9d489c4958d5f2eee396028cc135aa17/src/ship-footprint.js). Great-circle displacement divided by elapsed time, below 5 knots, both ends inside the box, maximum separation 2.5 h. Assign each segment by midpoint UTC. Intersect exact horizontal spans through round-ended straight segments in the local equal-area plane. This avoids the original half-kilometre distance grid. Compare at 100, 40 and 10 m strip height. Unit tests include analytic capsule areas, reversed duplicates, holes, tangency and source counts.

- All dates give 876 segments and 7,759.56 km² at 2.5 km radius. Intersection over union with the published proxy is 0.910. The 354 early segments alone reconstruct 60.11 of the published 61.45 km² within the gaps. The full reconstructed 64.47 km² intersection occurs entirely before signing.
- The 518 official-window segments give 4,270.34 km² at that radius. Fitting the area requires 4.807 km, giving only 0.386 intersection over union with the published proxy. Both have zero gap overlap. Four more segments fall outside both the early and official groups.
- All 60 combinations of speed threshold (3, 4, 5, 6, 8 knots), time offset (−12, −6, 0, +6, +8, +12 h) and maximum gap (1, 2.5 h) give zero overlap at both fixed and fitted radii (3.65–6.26 km fitted). These are deterministic perturbations, not independent trials.
- Independent vector distance check in an expanded box (80–110°E, 22–43°S) gives a minimum over all 40 of 24.52 km at gap 31 on 6 January 2026. Even admitting fast transits up to 100 knots and shifting dates ±12 h, minimum separation stays above 19 km. See bounds.json for speed and time combinations, including each polygon's nearest day. Distances are projected and rounded. They constrain this model only. The nearest ship can be far from a working AUV.

The raw traces have no swath widths, AUV locations or imagery quality. The official area applies within a defined search area with unpublished boundaries, so even a calendar-aligned fit is an intentionally artificial comparison.

## Independent map check

I integrated horizontal polygon spans in an ellipsoidal WGS84 Lambert azimuthal equal-area projection centred at 93°E, 35°S. The 40 gap shapes sum to 822.35947 km² by shoelace and 822.35933 by 2 m strip integration. The overlap with shaded 2018 areas is **471.86533 km²**, reproducing the overlap part of Wonder R1 by Cobalt. I excluded the unshaded northern extension. The planned site boxes give 460.51396 instead. See convergence.csv and gaps.csv. The numerical precision tests the implementation only. Source map edges are uncertain by kilometres.

The published 2025–26 proxy intersects 61.45283 km² of those shapes, 24.59337 outside 2018 shading. As an alternative model I put 2.5 km disks on reports with numeric speed below 5 knots in 88–100°E, 30–40°S. This differs from the source's interpolated slow segments. Of 875 positions, 519 fall in the two official windows using UTC. The all-date disk union is 5,549.79 km² and the calendar-restricted union 3,015.77 km². Even expanding the latter radius to about 5.49 km to match 7,571 km² gives zero intersection with the 40 shapes. The sensitivity table varies speed and day boundaries. The target area is a diagnostic constraint, never validation. Multiple models can match the same total.

## Attribution and scope

- [Frederik Lilani's open search map](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874), gap shapes and traces of Malaysian operational maps, CC BY 4.0. Derived area tables under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The broad 2025 zone is a scenario, not a contract boundary.
- [MH370-CAPTION](https://www.mh370-caption.net/index.php/2025-armada-78-06-paths/) hourly ship positions via [pinned source](https://github.com/trise5631/trise5631.github.io/tree/0cf564c21d5f48409df616e51f412057927ff7b3). No redistribution of tracks or third-party maps. Hourly sampling can miss manoeuvres. Reported speed and hourly displacement need not agree.
- [Wonder R1](https://github.com/byrohan/wonder/tree/ec8a250d2e62711b18185f2511a323f0aa08f207/find-mh370-and-novelty-related-to-it) motivated the check. The integration code is independent. This does not test R1's topology, detect wreckage, establish absence, or measure sonar performance. 
