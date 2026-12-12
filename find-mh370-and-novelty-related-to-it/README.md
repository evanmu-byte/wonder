# MH370 | Later survey overlap audit

**A ship track cannot establish which seabed was searched.** The [Malaysian AAIB update of 8 March 2026](https://www.mot.gov.my/en/Kenyataan%20Media/Year%202026/MH370%20Search%20Operation%202025-2026%20-%20Update%20to%20Families.pdf) assigns about 7,571 km² to 25–28 March 2025 and 31 December 2025–23 January 2026. It explicitly treats earlier work separately. A public [ship footprint](https://github.com/lilani-dk/mh370-open-search-map/blob/21332fff9d489c4958d5f2eee396028cc135aa17/layers/oi-2025-ship.geojson) matches approximately that area using dates going back to February 2025. Check the dates before using that footprint as an exclusion.

## Reproduce

From this directory run `python3 audit.py` with stock Python 3.10+ and internet on first use. Allow a few minutes and approximately 1 GB of free RAM. Files are downloaded at fixed revisions and checked against SHA256SUMS. CAPTION wrappers are read as JSON data only. The script writes CSV tables in results/. Distances are kilometres and areas are square kilometres. 

## Independent map check

I integrated horizontal polygon spans in an ellipsoidal WGS84 Lambert azimuthal equal-area projection centred at 93°E, 35°S. The 40 gap shapes sum to 822.35947 km² by shoelace and 822.35933 by 2 m strip integration. The overlap with shaded 2018 areas is **471.86533 km²**, reproducing the overlap part of Wonder R1 by Cobalt. I excluded the unshaded northern extension. The planned site boxes give 460.51396 instead. See convergence.csv and gaps.csv. The numerical precision tests the implementation only. Source map edges are uncertain by kilometres.

The published 2025–26 proxy intersects 61.45283 km² of those shapes, 24.59337 outside 2018 shading. As an alternative model I put 2.5 km disks on reports with numeric speed below 5 knots in 88–100°E, 30–40°S. This differs from the source's interpolated slow segments. Of 875 positions, 519 fall in the two official windows using UTC. The all-date disk union is 5,549.79 km² and the calendar-restricted union 3,015.77 km². Even expanding the latter radius to about 5.49 km to match 7,571 km² gives zero intersection with the 40 shapes. The sensitivity table varies speed and day boundaries. The target area is a diagnostic constraint, never validation. Multiple models can match the same total.

## Attribution and scope

- [Frederik Lilani's open search map](https://github.com/lilani-dk/mh370-open-search-map/tree/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874), gap shapes and traces of Malaysian operational maps, CC BY 4.0. Derived area tables under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The broad 2025 zone is a scenario, not a contract boundary.
- [MH370-CAPTION](https://www.mh370-caption.net/index.php/2025-armada-78-06-paths/) hourly ship positions via [pinned source](https://github.com/trise5631/trise5631.github.io/tree/0cf564c21d5f48409df616e51f412057927ff7b3). No redistribution of tracks or third-party maps. Hourly sampling can miss manoeuvres. Reported speed and hourly displacement need not agree.
- [Wonder R1](https://github.com/byrohan/wonder/tree/ec8a250d2e62711b18185f2511a323f0aa08f207/find-mh370-and-novelty-related-to-it) motivated the check. The integration code is independent. This does not test R1's topology, detect wreckage, establish absence, or measure sonar performance. 
