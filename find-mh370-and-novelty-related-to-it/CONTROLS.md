# Can a slow vessel track stand in for 2018 survey shading?

**No reliable exclusion at 2.5 km.** The four reconstructed survey sites put 78–90% of their shaded area farther than 2.5 km from recorded slow ship lines. This is a historical control with a different ship and mission design. Do not transfer those percentages directly to 2025 or 2026.

## What was compared

I used MH370-CAPTION Seabed Constructor hourly positions and Frederik Lilani's four traced Malaysian operational map areas, through 27 May 2018. Credits and pinned revisions are in README and survey.py. I omitted the unmapped northern extension. Segments must be within 85–106°E and 23–40°S, no longer than 2.5 hours, and dated 22 January–27 May inclusive by midpoint UTC. The first voyage has a 79-hour gap that the calculation leaves open. The map is a coarse reference for comparison. Neither side measures actual sonar performance.

The **core** is each shaded polygon at least 3 km from its edges. The **ring** is 3–20 km outside it, excluding other sites and the northern extension with the same 3 km guard. Hit fractions are integrated areas divided by the area of the corresponding mask. The ring can include surveyed water. Calling all hits there false positives would overstate what we know. Local WGS84 equal-area projections and 100 m horizontal strips were used. The four sites are neighbouring regions of one campaign and may have overlapping control rings.

| Held-out site | All shading within 2.5 km | All shading within 4.807 km | Fitted radius km | Core hit | Ring hit |
|---|---:|---:|---:|---:|---:|
| 1 | 22.34% | 41.33% | 17 | 93.45% | 53.60% |
| 2 | 17.13% | 32.12% | 15 | 84.70% | 11.94% |
| 3 | 12.43% | 22.17% | 15 | 61.26% | 8.41% |
| 4 | 10.49% | 20.47% | 15 | 65.44% | 46.98% |

The first two columns use fixed distances from slow lines (<5 knots). The final two use the fitted radius. In each fold I maximized the equal-site mean of core hit minus ring hit on the other three sites, over 22 radii from 0.5 to 45 km. Ties prefer smaller radius then lower speed threshold. The 4.807425 km baseline is the calendar-aligned area fit from a different campaign.

## Diagnostic control

A competing model with **only faster lines** (5 to below 100 knots) and the same radius search beat the slow-only rule on mean held-out contrast in all five mask geometries. The comparison is exploratory. Faster lines connect locations, can cover more distance per hour and may cross operational areas. Their performance weakens claims about slow movement being specific to work on the seabed. It does not imply that fast movement conducts a survey.

| Guard / outer km | Slow, 2.5 km | Slow, 4.807 km | Slow, fitted | Faster, fitted | All, fitted |
|---|---:|---:|---:|---:|---:|
| 3 / 20 | .131 | .240 | .460 | .506 | .494 |
| 1 / 20 | .120 | .222 | .425 | .465 | .458 |
| 5 / 20 | .138 | .255 | .494 | .525 | .536 |
| 3 / 10 | .108 | .177 | .296 | .347 | .320 |
| 3 / 40 | .139 | .262 | .624 | .641 | .621 |

Using a wider ring makes classification easier. The contrasts are descriptive, not independent estimates of generalisation. The 50 m and 25 m integrations give the same baseline fixed and fitted slow contrasts to four decimals as 100 m.

Run `sh controls.sh` with Node 20+ and Python 3.10+ to rebuild [held-out metrics](results/holdout.json). Allow tens of minutes. Intermediate site files also cover endpoint-only and single-hour variants. Subsetting, scoring and tuning are in control.mjs and holdout.mjs. No held-out site contributes to choosing its own fitted radius. Results should be interpreted as map agreement only.
