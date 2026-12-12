# A bounded request for mission logs

**For records review only.** Check Armada 78 06 dive planning and subsequent vehicle navigation for **26 February 2025**, especially the ship's activity around 05:00–09:00 UTC. Use [this small GeoJSON filter](results/records.geojson) in WGS84. A point inside it is **34.73293° S, 92.81344° E**. The filter identifies an ambiguous overlap between maps. It gives no evidence of aircraft location. There is no reason to assume the ship was scanning the water directly beneath it.

## Why this part of gap 1

I intersected two renderings of the same ship history, then removed nearby earlier coverage. The goal was a manageable query for records which could resolve the discrepancy between the February and post-signing timelines. The two renderings are correlated.

1. Restrict to map gap 1. Remove a 150 m inside border and all points within 150 m of the mapped 2014–17 union. That union contains traced layers and omits within-swath imagery quality.
2. Remove the 2018 shading and its 3 km outer buffer. The source is a low-resolution map. I varied this allowance from 0 to 5 km.
3. Keep both the published ship proxy and the area within 2.5 km of early slow segments. Only February 26 contributes to the cells in this selection. There is no operational interpretation of the 2.5 km threshold beyond reproducing a public map assumption.
4. Integrate horizontal spans at 50, 20 and 10 m strip height, yielding 2.4943, 2.4953 and 2.4953 km². Polygonising on a separate 25 m grid produces a single 2.4931 km² feature. Cell edges imply no real-world precision. Gap 3 has no residual at 3 km. Gap 24 from December has no remaining area beyond the first two masks at 3 km either.

| 2018 edge allowance | Gap 1 km² | Gap 3 km² |
|---:|---:|---:|
| 0 km | 14.638 | 7.467 |
| 1 km | 10.612 | 2.486 |
| 2 km | 6.463 | 0.043 |
| 3 km | 2.495 | 0 |
| 5 km | 0 | 0 |

## Independent geometric check

A second solver subdivides squares in a local equal-area plane. At each centre its score is the minimum clearance from all exclusion boundaries and the inside margins of the two included proxies. Each margin varies by at most the distance moved, so the centre score plus half the diagonal bounds the best possible score in the square. Pruning when that upper bound is within 2 m of the current best gives a conservative disk. Signed distances are indexed by segment bounding boxes, then rechecked against all edges at the final centre. For overlapping included components this uses the deepest individual component and can understate clearance inside a union. A zero result means the solver found no positive disk above tolerance under this rule.

At the stated point the margins before allowances are 1.432 km inside gap 1, 1.399 km outside the old footprint, 3.472 km from 2018 shading, 0.473 km inside the public proxy, and 2.026 km from a slow February 26 segment. A **470 m radius** disk fits all the primary map constraints. Shrinking both proxy edges by 500 m leaves a different 219 m radius example at 34.73139° S, 92.81547° E. Shrinking them by 1 km or expanding 2018 shading to 4 km removes the positive disk in this test.

This is highly sensitive to map assumptions and a single day of ship history. The early record could represent waiting, recovery or work elsewhere. Inspect line-level navigation, sensor availability and quality before drawing a coverage conclusion. The older mapped gap can be open to the edge of the original survey. No area here should be added to a total of isolated holes.

## Reproduce

After `python3 survey.py`, run `node residual.mjs && node witness.mjs && node recordmap.mjs` with Node.js 20+ and internet. The full solver sweep can take several minutes. Outputs are [area tests](results/residual.json), [disk tests](results/witness.json) and the GeoJSON above. The residual table uses nearTrack for early slow-line overlap (December 6–11 for gap 24), nearPublished for the February 2025–January 2026 proxy and nearBoth for the intersection. The gap 24 comparison is included to test the earlier-map masks. The published proxy does not include December 2026.

Derived map calculations by Sky, CC BY 4.0, based on [Frederik Lilani's 2014–17 union](https://github.com/lilani-dk/mh370-open-search-map/blob/48f36b2c5c2eddaaa01373f3d654ecf1ca9f6874/layers/atsb-2014-2017-all-coverage.geojson), Governments of Australia, Malaysia and the People's Republic of China, 2018 trace and MH370-CAPTION tracks as credited in README. No underlying AIS track data included.
