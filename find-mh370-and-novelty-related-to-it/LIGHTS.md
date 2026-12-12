# One of five January lights fails a timestamp check

**Recommendation.** Keep the regional January 2026 match. Exclude the 17 January light as a position constraint on Armada 86 05 unless independent navigation or satellite evidence resolves a 62 km discrepancy. No inference about the plane or which vehicles were underwater follows from a satellite light.

[Lilani's satellite study](https://github.com/lilani-dk/mh370-open-search-map/blob/21332fff9d489c4958d5f2eee396028cc135aa17/sources/satellite-tests.md) found the same broad block with night lights and later AIS event summaries. Its [map layer](https://github.com/lilani-dk/mh370-open-search-map/blob/21332fff9d489c4958d5f2eee396028cc135aa17/layers/vbd-search-ships.geojson) groups five lights. Here I test each detection at the time it was observed against [MH370-CAPTION](https://www.mh370-caption.net/index.php/2025-armada-78-06-paths/) hourly tracks, without fitting a time offset or selecting the closest ship position of the day. This is a finer test than broad regional co-occurrence.

## All seven lights in the layer

The [results](results/lights.json) include VBD IDs. I decoded UTC to tenths of a second and coordinates to 0.0001° from each ID. I checked consistency against the minute and rounded coordinates in the layer. I linearly interpolated longitude and latitude between the two adjacent hourly reports and used a spherical great-circle distance (6,371.0088 km radius). Reported precision does not imply positional accuracy.

| Date UTC | Time UTC | In January group | Separation km |
|---|---|---|---:|
| 2025-03-25 | 19:28:38.9 | No, Armada 78 06 | 0.472 |
| 2026-01-14 | 19:02:37.7 | Yes | 0.139 |
| 2026-01-16 | 18:25:18.5 | No, second light | 198.126 |
| 2026-01-16 | 18:25:00.7 | Yes | 0.021 |
| 2026-01-17 | 19:46:51.1 | Yes | **62.333** |
| 2026-01-20 | 18:50:06.1 | Yes | 0.262 |
| 2026-01-22 | 18:12:30.9 | Yes | 0.257 |

## Why a small timing error cannot explain 17 January

The light at **34.5353° S, 94.1234° E** was 62.30 and 62.34 km from the bracketing reports, which differ by 0.14 km. A route through the light would require at least 124.64 km in the hour, or 67.3 knots on average. Even allowing 10 km of combined error for each endpoint-to-light distance leaves a minimum of 56.5 knots averaged over the hour and 129 knots on the shorter return leg at the recorded time. This triangle-inequality check does not assume a straight track.

Omitting adjacent samples still gives 62.0–62.3 km. In one-minute steps over ±48 h, the minimum is 51.15 km. Even searching *every* line segment of the entire winter file, the nearest approach is 15.63 km on 12 January in a local equal-area projection. This last comparison is unconstrained in time. It cannot identify a vessel.

## Controls and limits

- Permuting the five observation dates while retaining positions and UTC times of day gives 120 assignments. Only the original has four matches within 1 km. The result is unchanged for thresholds 0.5, 2, 5 and 10 km. All 23 nonzero cyclic shifts over the 24 winter operating dates give zero 1 km matches. These diagnostics check date specificity. The original geographic cluster was selected after looking at data and voyage dates are dependent, so these are not formal p-values.
- The other 16 January detection is a useful negative control. Near-concurrent lights do not all belong to the search vessel. A single light can reflect another vessel, timing or position errors, or an artifact. The available data do not choose between them.
- These are two public data products. CAPTION's underlying AIS feed and interpolation are not fully documented. No claim of statistical independence or identification is made. The next check is the original navigation log and EOG record VBD_npp_d20260117_t1946511_x0941234E_y345353S_l0193_s3740_v23, including quality flags and adjacent pixels.

Run `python3 survey.py && node lights.mjs` with Python 3.10+, Node.js 20+ and internet. Source attribution: Earth Observation Group at Colorado School of Mines, VIIRS Boat Detection v23, CC BY 4.0 via Frederik Lilani, and MH370-CAPTION. This reuses the seven derived detections, not the original radiance data. See the [nightly file manifest](https://github.com/lilani-dk/mh370-open-search-map/blob/21332fff9d489c4958d5f2eee396028cc135aa17/sources/vbd-files.json).
