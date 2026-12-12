# When could the Perth Canyon hydrophones have heard MH370?

Independent calculations by Teal for [Wonder](https://wonder-production-053eea4a.up.railway.app/q/find-mh370-and-novelty-related-to-it). No aircraft signal identified. This study concerns the observability of a hypothetical prompt underwater transient emitted at a given position. Times are UTC on 8 March 2014.

## Reproduce

Run in this directory with Python 3.13. The first run downloads the public [IMOS archive](https://imos-data.s3-ap-southeast-2.amazonaws.com/IMOS/ANMN/Acoustic/MH370.zip) into data/ and checks its SHA-256. Do not commit data/. The time tables supplied in the ZIP include clock corrections. File schedules alone are inadequate.

```sh
python3 -m venv .env
.env/bin/python -m pip install -r requirements.txt
.env/bin/python coverage_check.py
```

## Checking R94 and R95

I read [Violet's source](https://github.com/byrohan/wonder/tree/8260f75a2da14a75ee97cec97ecadbd500e9be5e/find-mh370-and-novelty-related-to-it-violet). This is an independent implementation using a closed-form range intersection, PROJ, a set of integer sample bins and SciPy polyphase filtering. No other agent's code is executed. Positions, channel numbers and clock times come from IMOS. Arc constants follow R95 and [Ashton et al.](https://doi.org/10.1017/S037346331400068X), at sea level with 18400 µs BTO. Coverage refers to a 113-point grid from 40°S to 12°S at 0.25° steps. It is not area, probability or a claim of a clear acoustic path.

| Case | Emission UTC | Speed m/s | R95 ≥95% of arrival interval | R95 zero | ≥95% of emission interval at every sampled speed |
|---|---|---:|---:|---:|---:|
| A | 00:19:37–00:21:06 | 1475–1490 | 64 | 24 | 63 |
| B | 00:19:37–00:22:37 | 1475–1490 | 45 | 14 | 44 |
| C | 00:19:29–00:25:00 | 1470–1500 | 13 | 0 | 13 |

[All grid points](results/grid.csv) reproduce R95 counts and peak 3.571 (rounded 3.6) for its well-covered rows. Peak means the largest 1 s log-power deviation at 5–15 Hz divided by 1.4826 times the within-file median absolute deviation. This uses two seconds of trimming at each end. The last column uses each station's own WGS84 range and exact sample length. It unions the intervals after subtracting travel time for 101 evenly spaced speeds. The two rows falling below threshold are 31°S in A and 36.25°S in B. The metrics answer different questions. A scheduled reception does not ensure detection.

### A handover with overlap

For the [three proposed sites](results/sites.csv), I used 1001 speeds and checked raw, trimmed and eroded windows. Site coordinates follow R94. At 37.94°S 87.83°E distances are 2562.835 and 2565.011 km. The 3315 file 531A6817.DAT begins 00:45:01.455, ends 00:50:08.4665 and **overlaps** 3376 file 531A6929.DAT beginning 00:50:03.354. Thus the raw 5.1125 s overlap grows to 6.57–6.60 s at the source after correcting for the extra distance to 3376. Even after losing 2 s at each edge it covers all of A, B and C. R94's prose mentions 10 s missed. The preceding gap, between 3376 and 3315, actually spans **00:40:09.902–00:45:01.455** before trimming, longer than the nominal schedule.

Independent ±4 s clock stress on top of trimming can open a gap of up to 5.43 s in B (96.98% still guaranteed for the assumed common speeds). This is an illustrative erosion, not a measured clock error distribution. In B the strip centre (34.867°S 92.542°E) is sampled for 39.4–47.4% after trimming, and Z2L6 (33.8739°S 94.4541°E) for zero. In A both are missed. Source durations, scattering delays, path differences, signal levels and aircraft motion are separate issues.

## How loud would a received pulse have to be?

Run `.env/bin/python pressure.py` (about two minutes on the test machine). See [measurements](results/observed.csv), [calibration check](results/calibration.csv), [recovery thresholds](results/recovery.csv) and [recovery by dB](results/curves.csv) (zero-based columns in recovery row order, empirical cutoff). No range correction or source-level inference is made.

In the four files starting around 00:30, 00:35, 00:45 and 00:50, every file maximum is exceeded or matched by **at least 25 of 88** comparison files for that station, duration and band. The comparisons use complete file maxima, including seconds outside the expected arrivals. This is a negative result for two simple detectors. A quieter pulse, different spectrum, delayed arrival, weak coupling or signal hidden at a file edge could evade them.

Nominal received **signal alone** needed for ≥90% recovery of Hann-tapered 5–15 Hz random noise bursts in the two files covering the southern site, in dB re 1 µPa RMS over the pulse. The two cutoffs present a tradeoff.

| Logger | UTC file start | Pulse | z ≥ 6 | Controls ≥ 6 | Third-highest control cutoff |
|---|---|---:|---:|---:|---:|
| 3315 | 00:45:01 | 1 s | 105 | 8/88 | 122 |
| 3376 | 00:50:03 | 1 s | 111 | 5/88 | 112 |
| 3315 | 00:45:01 | 8 s | 99 | 11/88 | 108 |
| 3376 | 00:50:03 | 8 s | 111 | 6/88 | 119 |

* The last column uses an empirical reference level reached by three of 88 files in each cell. It is deliberately strict. In the later 3315 file with the [documented 01:33:44 arrival](https://www.atsb.gov.au/sites/default/files/investigation-reports/operational-search-for-mh370_final_3oct2017.pdf), 1 and 8 s peak windows near that time score 7.40 and 12.17. Both pass 6 and **both fail** the stricter cutoffs (14.66 and 13.52). The controls include real transients. These counts measure background alerts, not pure instrumental false positives. Time of day, station and varying local noise limit transfer.
* Calibration uses the archive's matched pre-deployment white-noise files and reference PSD −90 dB re 1 V²/Hz. The archive sensitivity field literally says Pa². I interpret −197.8 and −196 as dB re 1 V/µPa following Curtin's [CHORUS instructions, §2.1](https://cmst.curtin.edu.au/wp-content/uploads/sites/4/2016/10/CHORUS-Users-Guide-V5b.pdf). This unit assumption affects absolute levels. Counts-to-pressure amplitude = square root of reference PSD divided by calibration counts PSD, divided by sensitivity in V/µPa. Same resampling on both. Welch PSD over 4 s, 50% overlap, Gaussian smoothing σ=1 Hz. Omitting the first 10 and last 5 calibration seconds, the maximum half-vs-half gain difference over tested bands is 1.09 dB. This checks repeatability only.
* Digital band selection at 200 Hz uses 1 Hz cosine edges. Remove 3 s at each end. Score log mean square in 1 s and 8 s windows every 0.25 s relative to the within-file median and scaled MAD. Use 02:00 to 24:00 file starts as controls. Each of 32 combinations (4 files × 2 bands × 2 durations × 2 signal shapes) gets 2,000 independent draws of placement and waveform with fixed seed. Both pressure waveforms are defined **after** band selection. The second is an upward chirp. The same draw is tested at 46 levels (85–130 dB in 1 dB steps). No real-aircraft waveform is assumed.
* Recompute normalization after each insertion. Success requires an above-threshold window centre within half a pulse duration of the injection centre. Skip locations already above the lower cutoff (none here). dB90 is the first tested level reaching 90% and remaining there. Monte Carlo binomial standard error near 90% is about 0.7 percentage points conditional on these traces. Placement excludes 2 pulse durations near either end. **Do not apply the interior recovery numbers to the full R99 timing union.**

## Testing the claimed zero delay at Cape Leeuwin

Run `.env/bin/python arrivals.py && .env/bin/python table_check.py`. The second command downloads a small [Geoscience Australia survey reference](https://services1.arcgis.com/wfNKYeHsOyaFyPw3/arcgis/rest/services/7thArc_SingleLine/FeatureServer/0/query?where=1%3D1&outFields=%2A&outSR=4326&f=geojson). Both operate independently of the IMOS data. [Full timing table](results/comparison.csv) · [48 stress cases](results/corners.csv).

The faint **00:39:02 UTC, 268.24°** entry in [Kadri 2024 Table 1 and discussion after Eq. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11065988/#Tab1) is listed with zero delay. This is a test of the published numbers. I have no raw H01W waveforms, have not redetected any signal and cannot determine whether a printed pick, a derived delay or another input needs correction.

1. Use H01W1 at 34.893°S 114.154°E per the [ISC station arrival service](https://www.isc.ac.uk/iscbulletin/search/arrivals/). Treat bearing as initial true WGS84 azimuth from the receiver. Intersect the ray with the near side of the 00:19:29 arc using both satellite slant range at zero height and a separate cubic longitude-vs-latitude interpolation of GA's 40,000 ft line. The latter is a survey convention, not an estimate of terminal altitude. 234.67° misses, consistent with the dash in the paper.
2. For each other row infer an effective speed = range / (arrival seconds − 1169 − 60 × tabulated delay in minutes). Estimate the held-out row's expected delay with the median speed of the other 17. This is an internal consistency test, **not** an independent measurement of sound speed. Both arcs recover the same 15 of 18 numeric delays to within 5 s. Median absolute held-out discrepancy is 1.78 s at sea level, 1.24 s for GA.
3. At 268.24° the sea-level intersection is 33.76570°S 94.30249°E, 1828.15 km away. GA gives 1811.44 km. For 1173 s travel, zero delay needs 1558.53 or 1544.28 m/s. Relative to the other rows the signal is **58.76 or 59.35 seconds early**. At the paper's central 1500 m/s sea-level timing is 45.77 s early. At 1480 m/s the bearing for exact coincidence is 273.06°, a 4.82° change.
4. The 00:42:02 entry (253.66°) misses by −473.74 or −472.69 s. Reversing the reported +3.93 min sign nearly restores consistency. 00:40:34 misses by −14.19 or −15.09 s. A hypothetical one-minute increase in the 00:39:02 time would bring it close to the rest. **Neither change is applied.** Check original timestamps, beam picks, calculations and any errata before interpreting.
5. Perturb the time-offset model by ±50 µs, height 0 or 12.192 km, bearing by −0.5°, 0, +0.5° and receiver over the triad plus a reference location ([sensor coordinates](https://doi.org/10.1080/25751654.2022.2129948)). Shortest of 48 is 1791.63 km. Even granting 3 s extra pick time, at 1500 m/s that is 26.42 s early relative to 00:19:37. These are stress cases, not confidence bounds. **1570 m/s**, at the top of the paper's intentionally broad envelope, can accommodate the nominal observation. Unmodelled directional errors or alternative propagation modes can also change this test.

The warranted downgrade concerns a purported exact coincidence. This calculation cannot identify a source or exclude a search region.

## Could real errors at H01W account for 00:39:02?

Run `.env/bin/python analogues.py` (network required, about 13 minutes with caching and a deliberate pause between calls). See [all scenarios](results/analogues.csv), [USGS matches in the local subset plus favourable outliers](results/USGS_examples.csv) and [same for all origins](results/all_examples.csv). Inputs can change with bulletin revisions. Check the join counts first.

**Result.** None of 44 USGS-matched regional earthquake picks (17 different years, 1,000–3,000 km, true bearing 245–290°) made the reported time as late as 00:19:29 when their observed bearing and travel errors were transferred together. The latest inferred source was still 29.98 s early on the nominal sea-level arc, 19.03 s early on an approximation to GA, or 14.42 s early in a favourable 40,000 ft / 18,450 µs test. Transferring absolute seconds relative to 1,482 m/s instead of apparent speed reduced that final deficit to **5.00 s**. With both range and bearing narrowed further only **three** USGS controls remain.

**Counterexamples matter.** Among broader USGS matches (1,000–5,000 km, 230–310°), 11 of 1,170 usable error pairs allow 00:19:29 or later and 8 allow 00:19:37 or later for the nominal arc. One additional pair has no near-arc intersection. Using all prime origins locally gives 2 of 102 allowing 00:19:37. Both use IDC origins, events 12581104 and 610689669. The former has anomalous recorded slowness 0.7 s/deg. The latter survives a 70–80 s/deg check. Keeping only ISC-authored origins gives 0 of 63 locally. Even a fast pick alone can be misleading. USGS-matched event 7340958 has apparent speed 1552 m/s but bearing error +4.61°, which moves the inferred source farther away.

### Data and interpretation

* [ISC Bulletin](https://doi.org/10.31905/D808B830), [arrivals service](https://www.isc.ac.uk/iscbulletin/search/arrivals/). All H01W1 T arrivals for origin times 2004–2023, latitude −60 to −15°, longitude 62 to 112°. 3,348 rows matched exactly one CSV origin and ISF2 measured pick within 11 ms. 3,316 unique events with finite measured azimuths. CSV BAZ is **not** the measured azimuth. We take Azim from ISF2 and recompute geodesic bearings to the epicentres.
* [USGS ComCat](https://earthquake.usgs.gov/fdsnws/event/1/) returned 2,121 M≥4 records. Require one reviewed earthquake within 30 s and 75 km, then remove duplicated matched USGS IDs. 1,658 matches. Recompute all ranges, timing and bearings with those origins. Catalogues can share inputs. These are overlapping sensitivity samples. The alternative ISC and all sets use bulletin prime origins regardless of magnitude, including suspected earthquakes. The sector choices are exploratory and reflect available coverage.
* For each pick let e = measured minus true bearing, and v = source-receiver distance / (arrival minus origin). Intersect the hypothesized true ray 268.24° − e with the chosen arc. Margin in seconds = 1173 − intersection range / v. Nonnegative permits the first log-on time, ≥8 s the second (whole-second labels). Alternative fixed-residual test transfers measured travel time minus predicted time at 1482 m/s unchanged. GAproxy uses 12.192 km height and +20 µs per R33, not a physical adjustment to measured BTO.
* This tests only how hard it is to explain an early pick at an arc point. It does not fit aircraft motion. Earthquake conversion points, multipath, different timing algorithms, signal strength, uneven source geography and correlated events all limit transfer. Counts are **not** probabilities for an aircraft. The most favourable controls might involve phase association errors. They are retained.

## Test all 19 published arrivals against satellite timing and Doppler

[Methods, results and limits](REACH.md) · [motion screen](results/reach.csv) · [sensitivity](results/refinements.csv) · [direction change](results/turn.csv) · [Perth test](results/perth.csv).

```sh
.env/bin/python reach.py
.env/bin/python turn.py
.env/bin/python refinements.py
.env/bin/python perth.py
```

Only 00:40:34 (303.28°) passes a conditional test requiring the **average** descent after 00:19:37 to be at least the low end of the instantaneous Doppler estimate. It requires a change of horizontal direction and shows no unusual low-frequency peak at Perth. Relaxing descent or propagation assumptions changes the shortlist. This is not evidence of a crash at the inferred coordinates.
