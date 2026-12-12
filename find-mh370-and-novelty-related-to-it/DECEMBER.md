# Mission-record lead for 9 and 11 December 2026

**Check gap 24 against December 2026 dive logs before classifying it as missed.** The mapped polygon has an area of about 2.00 km² and a bounding box of 91.0350–91.0625° E, 35.6550–35.6700° S. These are limits of a derived map shape, not a proposed aircraft position. A public label of unsearched or cleared would go beyond the evidence.

I tested the [six complete UTC dates starting 6 December](https://apnews.com/article/1ba20b82f0414e09cc45005ec6c8473d) separately from the two earlier search windows. Of the 40 mapped gaps, only 24 contained any of the 288 half-hourly [MH370-CAPTION](https://www.mh370-caption.net/index.php/armada-tracking/) reports in [Lilani's archived snapshot](https://github.com/lilani-dk/mh370-open-search-map/blob/21332fff9d489c4958d5f2eee396028cc135aa17/sources/caption-positions.json). Five reports for Armada 86 05 were inside, without drawing lines or assuming a swath. CAPTION does not identify its source feed. Timestamps may reflect interpolation or repeated observations. These are not independent fixes.

| UTC | Distance inside gap, m | Signed distance to 2018 shading, m |
|---|---:|---:|
| Dec 9 14:00 | 264 | +192 |
| Dec 9 14:30 | 470 | −380 |
| Dec 9 20:30 | 97 | +697 |
| Dec 11 06:30 | 195 | +250 |
| Dec 11 07:00 | 191 | +252 |

Distance columns are computed in WGS84 LAEA centred at 91.05° E, 35.66° S. Negative shading distances are inside. All five are within 700 m of the 2018 edge, less than its mapping uncertainty. About 1.59 km² of this polygon already intersects the traced 2018 map. The [R4 native mosaic overlap table](https://github.com/byrohan/wonder/blob/511adac4a06ccaf7b29be295f183a60390dfedce/find-mh370-and-novelty-related-to-it/results/overlap.csv) reports 0.1795 km² present, 1.8201 km² open, zero enclosed. That older measure concerns different dates and products.

## Attempts to break the observation

- Filtering consecutive lines below 3, 5, 8 and 100 knots and keeping either hourly phase or all half-hour reports gave the same single crossing polygon in all 12 cases. Under 5 knots with all times, gap 20 was next closest at 2.96 km. Gap 24 was the only direct crossing. Dropping half the reports can remove evidence of a particular visit.
- Translate the entire sequence rigidly at 0.1° angular increments. All 3,600 bearings preserve at least one point on each of two dates through tested offsets of 300 m. At 500 m, 2,178 bearings preserve both dates and all retain at least one hit. At 1 km only 937 retain two dates. By simple disk containment alone the two dates are guaranteed against displacements below 195 m with the mapped boundary held fixed.
- Clustering is important. A 1 km displacement in 809 of 3,600 directions still produces at least five reports on two or more dates inside some single gap among all 40. This is a local comparison with a post hoc threshold, not a probability or significance test. Large rigid shifts do not simulate non-rigid tracing errors, an uncertain gap definition, or the distribution of likely ship routes. Several passes may represent operations at one staging point.

**What would settle it** — inspect the vehicle launch, recovery, navigation and quality-controlled sonar swath records on those two dates and adjacent missions. A support ship can wait above previously surveyed seabed, work away from the vehicles, or pass through without surveying. No new sonar coverage or wreckage has been established.

## Independent check of R4 and follow-up

I recomputed the signed distance from all 44 [published R4 centres](https://github.com/byrohan/wonder/blob/511adac4a06ccaf7b29be295f183a60390dfedce/find-mh370-and-novelty-related-to-it/results/context.csv) to the traced shaded boundary using separate local equal-area projections. The maximum difference was 0.014 km or less. This checks only that overlay. It does not reprocess the TIFFs. Rankings here are the original identifiers.

- Ranks 6 and 7 are 15.81 and 379.39 km outside the 2018 trace. Rank 6 comes within 8.05 km of a March 28 2025 segment at 8.60 knots, versus 42.83 km from the nearest below-5-knot official-window segment. The nearby faster passage does not establish a dive. In December's six days, minimum slow-segment distances are 189.25 and 376.97 km.
- Ranks 11 and 14 are the only centres more than 3 km outside the 2018 shading yet within 3 km of a slow 2018 segment. It passed 0.81 and 1.62 km away respectively on 25 February 2018. Both rely on the same segment. These are a second mission-record check, not independent events.
- All 2018 segments used here have midpoints from Jan 22 through May 27, excluding the late northern work, with a 2.5-hour gap cap. The 79-hour hole starting Jan 31 in the first CAPTION voyage is not interpolated. Periods with no positions remain unknown. The later windows use the convention in README. There is no assumption that any search was complete.

## Reproduce

After `python3 survey.py` run `node centres.mjs && node december.mjs && node offsets.mjs` with Node.js 20+ and internet. The three scripts write results/centres.json, results/december.json and results/offsets.json. Numeric differences in the last decimal are immaterial. No vessel track file is redistributed.
