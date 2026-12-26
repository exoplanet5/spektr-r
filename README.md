# Spektr-R (RadioAstron) 2011-037A, NORAD 37755: orbit dynamics and tumbling state

Orbit of 2026 from the neocpsat astrometry, the 3:1 lunar resonance, a 100-year ensemble of the future, and a 3D tumbling
model from the P13 light curve of 2026-12-19. Method and layout follow `~/ciscluar/Change3`. Written 2026-12-20.

## Results in short

**Orbit**
- **2026.** One trajectory joins the January and Nov–Dec astrometry (302 positions, 6.5″ rms). Eccentricity rose from 0.77 to
  **0.958**, perigee fell from 40,100 km to **8,543 km radius (2,165 km altitude) on 2026-07-28 16:17 UTC**, the equatorial
  inclination went from 87° to 1° (August) and back to 29°, and the node turned from 316° to 130°. No lunar pass came inside
  74,900 km: it is a lunisolar eccentricity–inclination cycle, the seventh since launch (2.2–2.5 yr apart).
- **3:1 resonance.** The period has stayed between 8.1 and 10.4 d since 2011, around the resonant 9.107 d, but the orbit is
  not locked. It circulated inside the resonance in 2011–16 (P ≈ 8.6 d), outside in 2019–25 (P ≈ 9.5 d), and crosses back and
  forth from 2026 on. IBEX, in the same resonance, keeps three fixed apogee directions and P = 9.09 d (8.8–9.4) (plot 04).
- **Predictable to the end of 2028.** The 305 ensemble orbits agree through 2028 (apogee time 1σ: 2 min at the start of
  2028, 2 h at the start of 2029, half a day by mid-2029). What limits it is the radiation pressure, not the force model:
  this project's two codes agree to 15 km after two years, and the independent HPOP to 5 km after one year and 113 km after two.
- **Fate (100 years, 305 orbits).** Re-entry **53 %**, leaving the Earth–Moon system **43 %**, lunar impact 3 %, still in orbit in
  2126: 2 orbits. A tenth are gone by mid-2030, half by 2037, 90 % by 2055. Repeat runs give 53–57 % re-entry.
- **Time in the 3:1 zone:** median 5.9 yr from now (5–95 %: 2.8–32 yr). 150 of 163 re-entries happen from inside the zone; every
  escaping orbit first leaves it through lunar passes, a median 5 yr before it escapes.
- **Earliest re-entry: mid-2029.** The next deep perigee minimum (2029–30) is 11,100–13,100 km radius if the radiation
  pressure stays as fitted, but it depends on that coefficient. With the AMR 5–17 % lower (0.0140–0.0160 m²/kg) the perigee
  comes down below 1,500 km altitude, and 22 of those 78 orbits go below 120 km between 2029-07 and 2030-08. The 2026
  year-average AMR (0.0146–0.0151) lies in that band. The AMR is set by the attitude.

**Tumbling** (two nights: 2026-12-19, 480 × 20 s; 2026-12-25, 379 × 8 s)
- **The spin changed.** Turn period **107.803 ± 0.002 s** on 12-19 and **106.963 ± 0.010 s** on 12-25: 0.84 s shorter in six days. It is not
  an alias, a light-time or a viewing effect. The wobble period is 717–718 s on 12-19; the short second night agrees (725 ± 14 s).
- **The dish flips end over end.** The dish axis is 80–84° from the line of the angular momentum (medians of the five solutions).
- **Axis line in space:** RA 8–18° or the opposite direction, Dec −17° to +28° depending on the solution. Three solutions fit equally well:
  RA 13° Dec −17°; the same line with the opposite sense, RA 192° Dec +17°; and RA 8° Dec +28°. The sense of rotation is not determined.
- **Open conflict:** the best fits turn about an axis 15–36° from the wing axis. An intact spacecraft can turn steadily only about an axis
  near Z. Holding the model to that fits less well (ln likelihood 18–22 lower), but both groups of flashes, which were not fitted,
  follow fixed directions of the body only in those solutions.
- **Reflectance:** dish front 0.28–0.32, dish back 0.13–0.20 (diffuse + glossy, visible).
- Interactive view: `tumbling_3d.html` (open in a browser). Details: *Two-night inversion* below.

## Data

| what | source | use |
|---|---|---|
| 2011-07-18 → 2026-01-01 | Bill Gray's TLEs `~/tles/11037a11…25.tle` (ranges from `tle_list.txt`), hourly | history (plots 01, 04) |
| 2026-01-07 → 01-18 | neocpsat: ST26A02, A11x8BK, A11x8BM, A11x9z4, CE288W2, A11xpxR, A11xtrp, A11xtlq, A11xtGV, CE44PF2, A11xxSR; 70 positions, 14 stations | January arc, linked fit |
| 2026-11-10 → 12-19 | neocpsat: A11JwIW, A11Jzqh, A11K290, C46UX71, GS26066, A11KdL1, A11KdHV, A11KeYH, A11KCQj, C46YFC1, A11L2Ey, A11LaYm; 215 positions, 34 stations | Nov–Dec arc, linked fit, prediction |
| 2026-12-19 17:05 → 19:55 UTC | `photometry/measurements.csv`: 480 × 20 s, RASA 11 + QHY268M, Lum | light curve; 429 positions as 17 ten-minute P13 normal points in the fits |
| 2018 → 2025 (gap in 2020) | Bill Gray's TLEs for IBEX, `08051a*.tle` | comparison in plot 04 |

- Seven positions flagged `x` in the neocpsat files are left out (H36, two T08, two M22, two G96).
- **The photometry frames are P13 astrometry.** Against the Nov–Dec orbit fitted without them, the 429 measured positions are
  +0.29″ / +0.48″ (RA / Dec) off with 0.33″ / 0.48″ scatter, flat over the session. Solving the site from them gives
  115.5694° E, 39.8305° N, 0.99 km: P13 (Baihuashan) to 0.3 km. The `alt` and `airmass` columns of the CSV imply a site
  36 km further east (115.99° E, 39.89° N); they were probably computed with another site setting.
- Bill Gray's 2025 file is a prediction from mid-2025; at 2026-01-01 it is 4,037 km from the linked fit.

## Force models

| code | forces | used for |
|---|---|---|
| `src/force.py` (numpy, DOP853, rtol 1e-12) | EGM96 4×4 (8×8 optional) in the Earth-fixed frame, Moon, Sun, Venus, Jupiter (DE440), Earth's Schwarzschild term, A1/A2/A3 as Find_Orb defines them, with the Earth's shadow | the fits and the 2026 trajectory |
| `src/fastprop.py` (numba, DOP853 step ∝ √(r³/GM)) | the same without A2/A3 (penumbra linear) | ensemble; 100 yr of one orbit in 0.2 s |
| `src/dyn2.py` (from Change3) | J2, Moon, Sun, A1/A2/A3 | comparison only |
| HPOP `3a16d07` via `hpop_api` (2026-12-20) | Moon harmonics, Earth GGM03C 8×8, Sun, planets, SRP (`cr=1, amr=0.016857`), `de440s.bsp` | independent check |

- **The Earth's tesseral terms are needed.** With J2 only, the Nov–Dec arc (perigees at 23–34 thousand km) fits to 1.68″ and
  gives AMR 0.0159; with EGM96 4×4, 1.15″ and 0.0169. 8×8 changes nothing on that arc.
- **Find_Orb's state** (neocpsat page of 2026-12-19, AMR 0.01706) leaves 3.3″ in this model and is 2.0 km and 9.7 mm/s from the
  nominal. That is the size expected from the mirrored east-west terms described in `~/ciscluar/neocpsat/find_orb_bug/REPORT.md`.
- **Three codes agree** from the nominal state (`src/hpop_check.py`, `data/hpop_check.log`; km after 30 d / 180 d / 1 yr / 2 yr / 3 yr):

| pair | 30 d | 180 d | 1 yr | 2 yr | 3 yr |
|---|---|---|---|---|---|
| `fastprop` − `force.py` | 0.0 | 0.1 | 0.1 | 15 | 588 |
| HPOP `3a16d07` − `force.py` | 0.1 | 0.4 | 5.0 | 113 | 3,835 |
| HPOP `3a16d07` − `fastprop` | 0.2 | 0.5 | 5.1 | 128 | 4,148 |
| HPOP with a point-mass Earth and no planets − `force.py` | 48 | 737 | 3,089 | 26,249 | 75,712 |

- HPOP got its Earth field and planets during this work (commit `3a16d07`, 2026-12-20 17:09); before it, HPOP (`8a84594`) had a
  point-mass Earth, which is wrong by 2,500–3,100 km after one year for this orbit (last row). HPOP with `earth_degree` 4, 8
  or 12 gives the same result to 30 km after two years.
- The ensemble uses `fastprop` because it is fast (100 years of one orbit in 0.2 s) and stops at re-entry, impact or escape.
- **The Earth's field must be kept at all distances.** A first version of `force.py` dropped the harmonics beyond 250,000 km:
  J2 there is still 7e-12 km/s², a tenth of the radiation pressure, worth 0.7 km in 30 days. A first version of `fastprop`
  kept only J2 beyond 100,000 km: the tesseral terms dropped there cost 600 km after two years. Both were corrected and the
  fits and the ensemble redone.

## Orbit fits (`src/fit_orbit.py`, `src/fitarc.py`, `src/obs.py`)

Weights as Find_Orb: 0.5″ per NEOCP position, 0.3″ per P13 normal point, plus 1 s of timing along the track. Residual rms values
are two-dimensional (RA·cos δ and Dec together); divide by √2 to compare with Find_Orb's "mean residual".

**Nov–Dec arc** (2026-11-10 → 12-19, 232 positions; the start of the prediction)

| epoch 2026 Dec 19.0 TT | nominal: state + A1 |
|---|---|
| position (km, geocentric J2000) | −231,977.2, +238,202.8, +14,200.8 (± 0.07 each) |
| velocity (km/s) | −0.1612986, −0.4142411, +0.2164582 (± 0.3–0.7 mm/s) |
| a / e | 185,311.9 km / 0.824177 |
| i / Ω / ω | 29.0798° / 129.8369° / 180.3384° |
| q / Q / P | 32,582 km / 338,042 km / 9.1887 d |
| AMR (Cr·A/m) | **0.01686 ± 0.00008 m²/kg** |
| residuals | χ² 756 for 464, rms 1.15″ (0.81″ per coordinate; Find_Orb 0.79″) |

| variant | rms | AMR | from the nominal at epoch |
|---|---|---|---|
| state + A1, A2, A3 | 1.08″ | 0.01704 (A2 +6 %, A3 +1 % of A1) | 0.41 km, 3.5 mm/s |
| without the P13 points | 1.17″ | 0.01689 | 0.32 km, 0.9 mm/s |
| uniform 0.5″ | 1.13″ | 0.01676 | 0.37 km, 1.3 mm/s |
| no timing sigma | 1.13″ | 0.01676 | 0.19 km, 1.0 mm/s |
| gravity only | 8.88″ | 0 | |

- Radiation pressure is measured: without it the residuals are eight times larger.
- **Consistency with the spacecraft.** AMR 0.0169 m²/kg and a mass of 3,300–3,660 kg give Cr·A = 56–62 m². The 10-m dish is
  78.5 m²; a dish turning about an axis in its own plane shows the Sun 50 m² on average, plus bus and wings.

**January arc** (2026-01-07 → 01-18, 70 positions): rms 1.55″, AMR 0.020 ± 0.0035 (not constrained by 11 days).
a 182,324 km, e 0.79598, i 81.593°, Ω 315.626°, ω 357.636°, q 37,198 km, P 8.967 d at Jan 13.0 TT.

**Linked fit** (both arcs, epoch Dec 19.0 TT, integrated back through 39 perigees)

| fit | rms all / January / Nov–Dec | radiation terms |
|---|---|---|
| Nov–Dec orbit carried back, not refitted | January 409″ (1,402 km at Jan 13) | AMR 0.01686 |
| state + A1 | 8.13″ / 11.2″ / 6.9″ | AMR 0.01506 |
| **state + A1, A2, A3 (used for 2026)** | 6.49″ / 11.3″ / 4.0″ | A = (66.8, −20.5, −1.0)·10⁻¹² km/s²; A1 ≙ AMR 0.01465 |

- The Nov–Dec orbit alone, carried back 11.5 months, already lands 0.11° from the January positions.
- **No constant radiation-pressure law fits the year to its noise** (1.1″). The year-average AMR (0.0146–0.0151) is 11–13 % below
  the Nov–Dec value (0.0169), and A2 comes out at −31 % of A1, too large to be a real constant transverse force.
  Changing the Earth field to EGM96 8×8 (8.8″) or leaving out the Earth's shadow (7.0″) moves the residuals by about 1″
  without removing the strain (`data/fit_linked_tests.log`), so it is not in the gravity model. It is most likely in the
  radiation pressure of a tumbling dish, but see *Radiation pressure check* below: this is open.
- The two linked variants agree on the trajectory: lowest perigee within 7 km and at the same minute, e max 0.9575 / 0.9576.

## Orbit in 2026 (plots 02, 03; `data/perigees_2026.csv`, `data/traj_2026.npz`)

| | January | late July | December |
|---|---|---|---|
| e | 0.77 | **0.958** (max) | 0.824 |
| perigee radius | 40,110 km | **8,543 km** (2026-07-28 16:17:15 UTC, 9.55 km/s) | 32,580 km |
| period (osculating) | 8.5–9.0 d | 9.0 d (10.1 d in April, 8.3 d in September) | 9.19 d |
| i to the equator | 87° | 1.0° (min, early August) | 29.1° |
| I to the Moon's orbit plane | 66° | 20° (min) | 53° |
| Ω (equator) | 316° | 300° → 140° through August | 130° |
| ω in the Moon's plane | 18° | 90° (at maximum e) | 148° |

- Eleven perigees between 2026-06-22 and 09-18 were below 12,000 km; seven below 10,200 km (3,800 km altitude).
- √(1−e²)·cos I about the Moon's plane stayed at 0.25–0.43 while e ran 0.77 → 0.96 → 0.82, and ω in the Moon's plane passed
  90° at maximum e: a Kozai–Lidov-type exchange driven by the Moon and the Sun. The Tisserand parameter stayed at 2.5–2.6.
- The equatorial inclination nearly vanished because the orbit plane, 20° from the Moon's, passed through the equator while
  its node on the Moon's plane turned; the jump of Ω by 180° in August is that passage, not a kick.
- Closest lunar pass of the year: 74,922 km on 2026-02-01, the closest since launch (before it: 76,032 km in late 2017).

## History and the 3:1 resonance (plots 01, 04; `src/analysis.py`, `data/per_rev.csv`)

θ is the longitude of the apogee minus the Moon's longitude at each apogee, in the Moon's orbit plane. In a locked 3:1
resonance θ takes three fixed values. The "3:1 angle" is 3 lunar revolutions minus 1 orbit, summed over revolutions; it stays
flat in a lock and runs when the orbit circulates.

| span | revolutions | mean period (range) | 3:1 angle | e | perigee radius | closest Moon |
|---|---|---|---|---|---|---|
| 2011-07 → 2016-07 | 214 | 8.587 d (8.23–9.12) | −12.2 turns | 0.57–0.96 | 8,083–75,568 km | 101,462 km |
| 2016-08 → 2018 | 97 | 9.042 d (8.24–10.15) | −0.7 | 0.58–0.94 | 10,560–82,068 | 76,032 |
| 2019 → 2025-07 | 253 | 9.525 d (8.28–10.17) | +11.6 | 0.55–0.94 | 13,284–88,307 | 88,156 |
| 2025-08 → 2026-12 | 56 | 8.986 d (8.23–10.07) | −0.7 | 0.60–0.96 | 9,768–75,670 | 74,938 |
| 2027 → 2029, nominal | 119 | 9.272 d (8.14–10.37) | +2.1 | 0.62–0.95 | 12,673–74,649 | 58,285 |

- **The period never left 8.1–10.4 d** in 15 years and 620 revolutions, ±12 % about 9.107 d. The long-term mean, 9.08 d, is the
  resonant period to 0.3 %.
- **It is not a lock.** Two long episodes sat on either side of the resonance, each with the period swinging by ±0.4 d twice a
  year: inside (8.6 d) to mid-2016 and outside (9.5 d) from 2019 to mid-2025. The spacecraft was still manoeuvring until
  contact was lost on 2019-01-11, so only the second episode is natural motion.
- Since August 2025 the period crosses 9.107 d several times a year (8.2 ↔ 10.1 d) and the 3:1 angle stays within a turn or
  two: the orbit is in the chaotic layer of the resonance. The nominal prediction keeps doing that.
- **IBEX** (2018–2025, 277 revolutions): mean P 9.09 d (8.79–9.39), the apogee never within 36° of the Moon's direction
  (θ near ±60° and 180°), 3:1 angle within 0.4 turn, no lunar pass inside 252,000 km, perigee 40–96 thousand km.
  Spektr-R's θ takes every value, and its passes reach 75,000 km (63,000 km from 2028).
- **Eccentricity cycle.** Seven perigee minima since launch, 2.2–2.5 yr apart: 8,800 km (2014.0), 8,083 km (2016.3),
  10,560 km (2018.1), 13,284 km (2020.6), 16,100 km (2022.5), 13,900 km (2024.5), 8,543 km (2026.6). The first three were
  with an active spacecraft.

## Prediction (`src/predict.py`, `src/predict_tests.py`; plots 05, 06)

**Ensemble.** Nominal, four fit variants and 300 Monte-Carlo orbits from the Nov–Dec fit, starting 2026 Dec 19.0 TT:
- states drawn from the formal covariance × 1.29² (χ² scale) plus the scatter of the variants: 0.37 km and 2.3 mm/s (1σ);
- each Monte-Carlo orbit has its own AMR, scattered by **10 %** (1σ) about the fitted value. The linked fit shows the
  year-average was 11–13 % lower than now, so a change of that size has already happened once;
- every orbit runs to 2126-12-19 or ends at re-entry (osculating perigee below 120 km altitude on the way in), lunar impact,
  or 3 million km from the Earth. 305 orbits × 100 yr take 70 s on 9 cores.

**2027 → 2028: one orbit** (nominal; `data/per_rev.csv`)
- Perigee stays above 30,700 km in 2027 and comes down to **14,490 km in 2028** (all 305 orbits within ±14 km).
  e 0.62–0.82 in 2027 and up to 0.93 in 2028; i 26–86°.
- Lunar passes begin to matter: 63,100 km on 2028-02-10 and 63,700 km on 2028-10-14, then 64,600 km on 2029-01-31, at the edge
  of the Moon's Hill sphere (61,500 km).
- 1σ of the apogee time (all orbits / those with AMR within 3 % of the fit): 0.2 / 0.04 min in spring 2027, 2 / 0.4 min at
  the start of 2028, 7 / 1.3 min in mid-2028, 2 h / 22 min at the start of 2029, 12 h / 1.7 h in mid-2029 (plot 06).

**2029 → 2030: the first branch point**
- Lowest perigee between 2028-12 and 2030-07: 11,100–13,100 km (5–95 %) if the AMR stays at 0.0169 (nominal 12,170 km), and
  6,540–16,970 km with the 10 % scatter.
- It is a smooth, folded function of the AMR (plot 05, lower left):

| AMR (m²/kg) | orbits | lowest perigee radius 2029–30 | re-enter by 2030-08 |
|---|---|---|---|
| 0.0138–0.0160 (5–18 % below the fit) | 83 | 6,510–7,860 km (130–1,490 km altitude) | 27 |
| 0.0163–0.0172 (the fitted value ± 3 %) | 64 | 7,850–13,260 km | 6 |
| 0.0172–0.0178 | 34 | 6,810–14,510 km | 0 |
| 0.0178–0.0200 | 78 | 10,580–17,260 km | 0 |

- Re-entry dates of those 33 orbits: 2029-07-15 → 2030-08-29.
- So the 2029 outcome can be settled by tracking the AMR through 2027–28, not by more precise astrometry now.

**After 2030: statistics only**

| by | re-entry | left the Earth–Moon system | lunar impact | gone |
|---|---|---|---|---|
| 2030 | 8.9 % | 0 | 0 | 9 % |
| 2033 | 28.9 % | 2.0 % | 0.7 % | 31 % |
| 2036 | 37.0 % | 8.9 % | 1.3 % | 47 % |
| 2041 | 43.3 % | 23.0 % | 2.0 % | 68 % |
| 2051 | 48.2 % | 35.4 % | 2.3 % | 86 % |
| 2126 | 53.4 % | 43.0 % | 3.0 % | 99.3 % |

- First re-entry 2029-07-15, first escape 2030-06-14, first lunar impact 2031-03-07.
- The two orbits still bound in 2126 have perigees of 49–60 thousand km and apogees of 297–385 thousand km.
- **A single orbit after 2029 is one draw.** The nominal passes the Moon at 36,100 km (2030-03-17) and 23,800 km (2030-09-25),
  leaves the 3:1 zone in late 2030 and escapes in 2035. Running the same 305 orbits a second time changes the fate of four
  in ten after 2030 and the shares by 2 points: differences at the rounding level grow by a factor of about a hundred a year.

**How robust the shares are** (same 305 orbits unless noted; `data/predict_tests.log`)

| run | re-entry | escape | lunar impact | bound in 2126 | re-entry before 2030 / 2035 |
|---|---|---|---|---|---|
| main (`data/ensemble.npz`) | 53.4 % | 43.0 % | 3.0 % | 0.7 % | 8.9 % / 35 % |
| main, second run | 55.4 | 41.0 | 2.6 | 1.0 | 8.9 / 35.1 |
| half the integration step | 57.0 | 39.7 | 1.6 | 1.6 | 8.9 / 34.4 |
| states only, AMR fixed | 43.0 | 53.8 | 2.6 | 0.7 | 0.0 / 30.2 |
| AMR only, state fixed | 59.3 | 38.7 | 1.0 | 1.0 | 10.5 / 39.0 |
| AMR scatter 3 % | 57.7 | 40.0 | 1.6 | 0.7 | 0.3 / 43.9 |
| J2 only (no tesserals, planets, shadow) | 38.4 | 58.4 | 3.3 | 0 | 11.8 / 25.6 |
| point-mass Earth | 64.6 | 29.8 | 2.3 | 3.3 | 0.0 / 12.1 |

- The sampling error of a share near 50 % with 305 orbits is ±3 %. With the full force model re-entry is 43–59 % and escape
  39–54 %; "about a third re-enter by 2035" holds in all of them. Roughly: half re-enter, four in ten escape.
- The simpler force models change the shares by 10–15 points, so the Earth's field belongs in this calculation.

**3:1 zone** (period band 7.9–10.6 d, five-revolution median; a stay ends after the last run of 20 revolutions inside it)
- Years in the zone from 2026-12-19: 2.8 / 4.0 / 5.9 / 10.4 / 31.8 (5 / 25 / 50 / 75 / 95 %).
- 154 of 305 orbits leave the zone before their end; 150 re-enter from inside it (the resonance does not protect the perigee).
- All 131 escaping orbits leave the zone first, a median 5.0 yr before they pass 3 million km; the 9 impactors 4.8 yr before.

**Limits.** Cannonball radiation pressure with a constant AMR per orbit, no drag (it would act only on the last passes),
no solar-system return of the escaping orbits, EGM96 only to 4×4, UT1 = UTC, precession–nutation frozen at the 2026 epoch.

## Tumbling state from the light curve of 2026-12-19 (plots 07–09)

**Superseded by *Two-night inversion* below**, except for the periods and the flash list. None of the poles found here predicts the second
night. This model had wings of half the real size and no white panels, assumed matte surfaces, and applied the Sun-distance term with
the wrong sign (corrected in `src/tumble.py` on 2026-12-26; its albedos below are 6 % too high).

**Data.** 480 exposures of 20 s every 20.97 s, 17:04:59 → 19:54:55 UTC (2 h 50 min, 94.6 rotations), P13, RASA 11 + QHY268M, Lum,
zero point on Gaia. Range 312,200 → 307,200 km, phase angle 53.6°. 429 points are used (51 are blended or below S/N 7).
Magnitudes run from 13.5 to 16.4.

**Two periods** (`src/fit_tumble.py periods`, `data/lc_periods.npz`)

| | value | how |
|---|---|---|
| rotation period P₁ | **107.804 ± 0.001 s** | Fourier series of order 6 seen through 20 s exposures, 369 smooth points |
| wobble period P₂ | **718.5 ± 1.5 s** = 6.665 P₁ | sidebands k/P₁ ± 1/P₂ of the smooth curve: χ² 886 → 531 for 18 more terms |

- **P₁ is not an alias.** The sampling (20.973 s) folds 3/P₁ and 4/P₁ to 50.4 s and 94.6 s, which is why those appear in the
  periodogram. The alias periods 26.05 s and 17.56 s fit worse (χ² 27,400 and 30,100 against 17,700 for all good points), and
  a 2.5-mag curve would not survive 20 s exposures at those periods. Doubling the period to 215.6 s does not improve the fit.
- Five exposures cover one rotation with 2.9 s to spare, so the rotation phase of the samples drifts through a full turn every
  64 min and the folded curve is densely covered.
- **Smooth curve:** two maxima per rotation, at phase 0.25 (13.85 mag) and 0.72 (15.1 mag), and two minima (16.4 and 16.1 mag).
  In reflecting area (ρ·A·cos i·cos e) that is 15.8 and 4.5 m² at the maxima, 1.5 and 2.0 m² at the minima. It repeats to a
  few per cent over the whole session.
- **Flashes:** 60 exposures stand more than 4σ above the smooth curve (`data/lc_flashes.csv`), none below. They come at fixed
  rotation phases but not at every rotation, which a body turning about a fixed axis cannot do:

| group | rotation phase | exposures | excess (20 s mean) | wobble phase |
|---|---|---|---|---|
| A | 0.985 (the minimum before the main maximum) | 22 | median 3.8, up to 18.6 m² | two windows: 0.24–0.39 and 0.55–0.66 |
| B | 0.755 (on the secondary maximum) | 32 | median 1.6, up to 2.7 m² | one window: 0.96 → 0.46 |
| C | 0.49 | 4 | 2.9–5.6 m² | 0.33–0.57 |

- The A flashes repeat every 20 rotations = 3 wobble periods (rotations 2, 4, 22, 24, 29, 31, 42, 44, 49, 51, 62, 64, 69, 71 …).
  The B excess returns every 6.65 rotations. Both give the same P₂ as the smooth curve.
- An 18.6 m² excess averaged over 20 s is a 0.2–0.5 s glint of magnitude 9–10: a flat, mirror-like surface a few
  hundredths of a square metre in effective size is enough at this range.

**Model** (`src/tumble.py`)
- **Body** (frame: +X dish boresight, Y solar-wing axis): 10-m paraboloid (f = 4.22 m), front and back as separate surfaces;
  hexagonal bus and instrument containers behind it (2.5 m across, 3.2 m long); focal container 4.0–5.3 m in front; two wings
  of 1.7 × 3.6 m turning about Y. 618 facets. Only the dish diameter and focal length are published; the rest is assumed.
- **Light:** Lambert facets, with the dish and the bus casting shadows and hiding facets for both the Sun and the observer.
  The five albedos (dish front, dish back, bus, solar cells, wing backs) are solved linearly inside every trial, limited to
  0.6, 0.7, 0.7, 0.25 and 0.6. Flashes are not modelled; the 60 flash exposures are left out of the fit.
- **Rotation:** Euler's equations for a free rigid body, integrated with RK4 (0.25 s). The model flux is averaged over each
  20 s exposure (11 samples). Directions to the Sun and to P13 come from the Nov–Dec orbit.
- **Search:** differential evolution, several runs from different seeds, 18–26 thousand trials each.

**Results** (`data/tumble_solutions.csv`, 369 points with a 2 % error floor)

| fit | χ² | angular momentum RA, Dec (ecliptic λ, β) | turning axis to +X / +Y / +Z | wobble | albedo front / back | B flashes: hit / quiet hit |
|---|---|---|---|---|---|---|
| no wobble, 9 runs | 902–959 | spread along the band (below) | 75–121° / 48–145° / 30–68° | — | 0.32–0.48 / 0.09–0.17 | 1 of 32 / 2 of 53 |
| **free wobble, best** (plots 08, 09, viewer) | **733** | **352°, +87°** (83°, +67°) | 115° / 152° / 79° | 1.0–3.7° | 0.30 / 0.16 | **29 / 3** |
| free wobble | 751 | 233°, +33° (218°, +50°) | 69° / 24° / 79° | 1.3–4.7° | 0.30 / 0.14 | 27 / 3 |
| free wobble | 760 | 346°, +87° (83°, +67°) | 116° / 151° / 78° | 0.4–3.5° | 0.31 / 0.16 | 25 / 0 |
| free wobble | 762 | 130°, −60° (178°, −71°) | 114° / 156° / 88° | 0.5–3.9° | 0.30 / 0.16 | 26 / 2 |
| free wobble | 773 | 130°, −60° (179°, −72°) | 113° / 149° / 70° | 0.9–2.6° | 0.30 / 0.17 | 29 / 4 |
| wobble, principal axes on the geometric ones, turn about Z; 9 runs | 1,072–1,124 | best 169°, −61° | 90° / 90° / 0° | 0.8–2.2° | 0.29 / 0.08 | 31 / 5 |
| no wobble, dish front kept dark (albedo ≤ 0.12); 9 runs | 1,299–1,971 | — | — | — | 0.11 / 0.70 (at its limit) | — |

- The free wobble has 12 nonlinear parameters, the spin-only fit 6; the wobble lowers χ² by 140–170. A Fourier series with the
  same two periods reaches 531 with 27 terms.
- Residual rms 0.074 mag (0.079 without wobble). χ² stays at 2 per point: the Lambert model, not the noise, sets the residuals.

What every solution has in common:
- **The dish flips end over end.** The turning axis is 69–121° from the dish axis in every solution; in the five best the
  dish axis stays 65–73° or 110–119° from the angular momentum.
- **The front is the bright face:** albedo 0.30 for the front (main maximum), 0.14–0.17 for the back (secondary maximum),
  0.14–0.17 for the bus. With the front kept dark the fit is worse by 400 and needs a back albedo above 0.7.
- **The wings are edge-on when the dish is face-on:** wing normals 79–90° from the dish axis.
- **The turning axis is nearer the wing axis than Z:** 24–31° from ±Y in the five best wobble solutions.
- **The wobble is small:** the turning axis stays within 0.4–1.3° to 2.6–4.7° of the angular momentum over the 718 s cycle.
- The angular momentum is 76–104° from the Sun–observer bisector, and the Sun sees 57–59 m² of the model on average.

**The flashes test the wobble.** They were not fitted. For each solution the direction of the Sun–observer bisector in the
body frame was followed through every exposure (plot 09). With the wobble, the bisector crosses one fixed body direction
(within 1.5°) in 25–29 of the 32 B-flash exposures and in only 0–4 of the 53 quiet exposures at the same rotation
phase. Without the wobble no such direction exists (1 of 32 against 2 of 53), because every rotation repeats the same track.
The A group is split the same way but less cleanly (3–9 of 22 against 0–5 of 59).

**What is not determined**
- **The direction of the angular momentum.** The smooth curve fixes it only to a band about 15° wide around the great circle
  90° from the Sun–observer bisector (plot 09). Three places on it fit: RA 352°, Dec +87° (χ² 733), RA 233°, Dec +33° (751)
  and RA 130°, Dec −60° (762). The first is formally best, but with χ² at 2 per point a difference of 20–30 is not decisive.
  One night at one viewing geometry cannot do better; a second night a week or more later (the bisector moves about 1° a day)
  would cut the band to a point.
- **Which principal axis the body turns about.** The same pole fits with the turning axis as the axis of smallest moment (733)
  or largest (760), and the fit pushes one moment ratio to the edge of its range (I₁/I₃ = 0.45 or 2.2) with the other within
  2–4 % of 1. Putting the principal axes on the geometric ones with the turn about Z, as the mass budget suggests, fits worse
  (1,072). So either the principal axes are tilted about 25° from the geometric ones or the assumed dimensions are off; the mass
  budget has Iy within 4 % of Iz, so a small asymmetry is enough to move the largest-moment axis toward the wings.
  (No longer valid: with the real wings Iy/Iz is 0.79–0.92, see *Two-night inversion*.)
- **The absolute albedos** rest on Lambert scattering and on the Gaia-G zero point (Sun at −26.90); the front : back ratio
  of 2 : 1 is better determined than either value.
- The wing angle and the albedos of the small parts trade against each other.

**Mass properties** (`src/inertia_estimate.py`, assumed mass split: reflector 1,100–1,700 kg, focal container 200–400 kg,
instrument containers, bus 1,080 kg, wings 2 × 40 kg)
- The largest moment is about Z, perpendicular to the dish axis and to the wings, in every case tried:
  Ix : Iy : Iz ≈ 0.76 : 0.96 : 1 (19,700, 25,000, 26,000 kg m² for the central case).
- A turn about Z then has a wobble period of 680–1,750 s (960 s for the central case; 745 s with a 1,100 kg reflector and
  a 300 kg focal container). The observed 718 s is inside that range, so a flat spin about the largest-moment axis with a
  small residual wobble is what the mass distribution predicts.
  (With the real wings the predicted range is wider and centred lower: 2.5–11 turns, median 4.1, against 6.65 observed.)
- A spin about the dish axis (the smallest moment) would not change the dish's brightness at all and is excluded by the
  2.5-mag amplitude.

**Radiation pressure check.** The wobble solutions show the Sun a rotation-averaged area of 57–59 m² (dish, bus and wings, with
shadowing; `data/tumble_solutions.csv`). The orbit gives Cr·A = AMR × mass = 56–62 m² for 3,300–3,660 kg, so Cr ≈ 1.0–1.1:
two independent measurements of the same area agree.
- They do not explain the lower 2026 average (0.87–0.89 of the December value). With the angular momentum fixed in space the
  best solutions keep the area within ±3 % all year (`src/area_year.py`, `data/area_year.log`); only a pole near the ecliptic
  (RA 193°, Dec +8°; χ² 908 without wobble) would give 0.85.
- So either the angular momentum moved during 2026 (gravity-gradient torque at the 8,500-km perigees, radiation torque on
  the dish), or the lower AMR of the linked fit absorbs another model error. This is open.

**Limits.** One night, one geometry, 20 s exposures on a 108 s rotation; Lambert surfaces only; assumed dimensions; principal
axes assumed fixed in the body (a rigid body: the wings and the dish petals do not flex). The sense of rotation is tied to the
pole solution and is not separately determined.

## Two-night inversion (plots 10–13, `tumbling_3d.html`; `src/run_inversion.sh`)

**Period of 2026-12-25.** Fourier series, phase dispersion, template timing and a quasi-periodic Gaussian process agree:
106.963 ± 0.010 s (0.008 s statistical, 0.006 s from the choice of flux column and frames). The value first quoted, 106.969 ± 0.007 s, is
confirmed; `phase_fold.csv` itself is folded with 106.9585 s. One common period for both nights is excluded, as are the aliases of both
cadences, half and double periods. A steady change needs −0.14 s/day; neither night is long enough to see it.

**Data.** 12-19: 369 points of the smooth curve (60 flashes left out). 12-25: 338 points of `mag_corrected` (neighbouring stars removed),
quoted errors × 1.4; the passage of a G = 12.95 star (t = 140–340 s) and frames with fewer than 600 zero-point stars are left out. Phase
angle 53.6° and 38.7°; the Sun–observer bisector moved 10.2° between the nights.

**Body** (`data/structure.json`: value, uncertainty and source of every dimension). Published: 10-m dish, f = 4.22 m, 27 petals, 3-m centre, 17.0-m
span, 1.5-m antenna, centre of mass. Scaled from the ILRS and protocol drawings (± 2–5 cm): wings 26.2 m² per side, bus, tanks, focal
container, cold radiator, −Z and ±Y plates. Unknown and left free: wing angle, pointing of the antenna. The model shows 91 m² along the dish
axis; the published profile area is 93 m². Not found in any source: the inertia tensor, the back of the wings, any optical measurement.

**Light** (`src/photomodel.py`). Ten materials, each with a diffuse term and two glossy lobes (Cook–Torrance, GGX, roughness 0.2 and 0.45); every
part shadows and hides every other. Tests (`src/test_photomodel.py`, `src/test_posterior.py`): Lambert sphere to 4·10⁻⁶; the glossy lobe never returns
more than it receives; 1,200 shadow rays against a triangle mesh. Left out: light reflected twice inside the dish (3–6 %), the back of the antenna,
glints of the solar cells.

**Motion.** Torque-free rigid body, one energy and one angular-momentum direction for both nights, separate rate and phase.
- *Free axis:* any principal axes and moments that a rigid body can have (0.45–0.995 of the largest).
- *Mass budget:* moments and axes from the component masses (`src/inertia_prior.py`; the split is assumed): Ix : Iy : Iz = 0.74 ± 0.11 : 0.85 ± 0.04 : 1. The
  largest moment is within 10° of Z in 93 % of the cases. The wing axis has the middle moment in 81 % and the smallest in 19 %, never the largest.

**Likelihood** (`src/posterior.py`). Measurement errors with a 3 % floor and a free scale, plus model error that repeats with the turn and wobble phase (a
Gaussian process, one per night, fitted to four solutions alike). The residuals of 12-19 correlate at +0.5 seven turns apart: treating them as
independent counts the same model error again and again. Reflectances are integrated out exactly inside their limits.

**Solutions** (medians and 95 % intervals within each solution; `data/posterior_summary.json`)

| | pole RA, Dec | dish axis to L | turning axis to Y / Z | residual 12-19 / 12-25 | ln L against A |
|---|---|---|---|---|---|
| **A** free axis | 13° (8–18), −17° (−22 – −13) | 80° (59–82) | 21° / 108° | 0.05 / 0.14 mag | 0 |
| **B** free axis, opposite sense | 192° (187–195), +17° (13–22) | 100° (97–104) | 165° / 80° | 0.05 / 0.17 | −3 to −4 |
| **E** free axis, other pole | 8° (1–11), +28° (18–33) | 84° (81–87) | 36° / 55° | 0.06 / 0.17 | −3 to −4 |
| **C** mass budget | 18° (−6–25), −4° (−12 – +16) | 83° (76–89) | 90° / 172° | 0.07 / 0.18 | −18 to −22 |
| **D** mass budget, opposite sense | 193° (181–196), +16° (8–22) | 99° (95–108) | 90° / 9° | 0.06 / 0.18 | −22 to −24 |

- ln L: range over a common noise model and one fitted to each solution. White noise would give −9, −24, −66 and −88: the ranking is the same, the
  confidence is not.
- **The sense of rotation is open** because each curve is almost its own mirror image in time (0.22 m² rms on 12-19 against a peak of 15 m²): the dish
  traces the same cone either way.
- **The azimuth of the turning axis about the dish axis rests on a few square metres** of white panels and film seen while the dish is edge-on. The
  dish itself is symmetric and carries no information on it.
- An intact spacecraft cannot stay near A's axis: a turn 1.6° from a middle axis leaves it within minutes. An axis near Y would have the largest moment only with
  both wings gone or folded, or many petals lost beside them; nothing points to that. A's axis is best read as a sign of remaining error in the
  shape or reflectance model.

**Flashes** (not fitted; `data/checks.json`; permutation test, p < 0.0025 means none of 400)

| | group A: flashes / quiet frames on one body direction | group B |
|---|---|---|
| A | 10 of 22 / 6 of 59 (p = 0.05) | 30 of 32 / 3 of 54 (p < 0.0025) |
| B | 17 / 27 (0.09) | 30 / 3 (< 0.0025) |
| E | 18 / 22 (0.003) | 21 / 0 (< 0.0025) |
| C | 18 / 9 (< 0.0025) | 28 / 3 (< 0.0025) |
| D | 20 / 13 (< 0.0025) | 32 / 7 (< 0.0025) |

- Only the mass-budget motions explain both groups. This is independent of the fit and points the other way than ln L.
- The direction is 4–43° (group A) and 17–26° (group B) from the nearest modelled flat surface: the mirrors are not identified.

**Reflectance** (diffuse + glossy, 95 %): dish front 0.28–0.33 in B and D, 0.29–0.34 in E, up to 0.43 in A; dish back 0.09–0.28 in B, D and E. The intervals of A and C are wider because a few per cent of their samples sit in side solutions. How the front
divides into diffuse and glossy is weakly known (A: 0.24 + 0.05, glossy part up to 0.27). The gap ring, container, side plates and antenna are set mostly by their priors.
The aluminium-coated front was expected at 0.45–0.80 when new.

**Checks**
- *Convergence:* two independent ensembles for A and for C reach the same peak, and their medians differ by 0.04 and 0.09 σ (0.31 at most). Single walkers mix slowly
  (R-hat 1.6–2.4), so the ends of the 95 % intervals are approximate. 3 % of C sits in a side solution.
- *Known answer:* data simulated from A with the full noise model return 12 of 12 attitude values and 19 of 19 reflectances inside their 95 % intervals. This
  tests the statistics, not the body model.
- *Area:* the models show the Sun 56–62 m² on 12-19; the orbit fit gives Cr·A = 56–62 m² for 3,300–3,660 kg (64 m² for 3,800 kg).
- *Torque:* the spin-up needs 2.2·10⁻⁵ N m along the angular momentum. That is 5 % of the published peak of the radiation torque, but the model
  body gets at most 0.3·10⁻⁵ from sunlight. Gravity gradient at the perigee of 2026-12-22 (32,720 km) averages out. The cause is open.
- *Fixed pole:* sunlight turns the angular momentum by 0.1–0.3° per day in the model, up to 2° between the nights. The fit neglects this. Over a year it can be
  tens of degrees, so a comparison with the 2026 average of the radiation pressure is not possible with a fixed pole.

**What would settle it:** a third night with a different Sun–spacecraft–observer plane, with exposures of 8 s or shorter, on a photometric night.

## Report page

`docs/index.html` is the report: orbit evolution, outlook and the tumbling model in one bilingual page (English / 中文), with
the figures embedded and a link to the interactive view. `src/build_report.py` builds it from
`report/spektr-r_report.md` and `report/spektr-r_report.zh.md`, and copies the full-resolution figures and
`tumbling_3d.html` into `docs/`, so that `docs/` is a complete static site (the GitHub Pages root of this repository).

## Plots

| file | content |
|---|---|
| `plots/01_orbit_2011_2032.png` | period, 3:1 angle, perigee/apogee, e, inclinations per revolution; ensemble band after 2026 |
| `plots/02_orbit_2026.png` | osculating elements through 2026, perigees, residuals of the linked fit |
| `plots/03_trajectory_2026.png` | 2026 in J2000 and in the frame turning with the Moon |
| `plots/04_resonance_3to1.png` | 3:1 diagnostics against IBEX |
| `plots/05_fate_2026_2126.png` | outcome shares with time, time in the 3:1 zone, the 2029 perigee against AMR, robustness |
| `plots/06_predictability_2027_2031.png` | spread of apogee times, lunar passes and perigees of the ensemble |
| `plots/07_lightcurve_2026-12-19.png` | light curve, folded curve, where the flashes fall, periodograms, P₂ scan |
| `plots/08_tumbling_model.png` | model against the data, components, ten rotations in time, the body as seen from P13 |
| `plots/09_pole_and_flashes.png` | angular-momentum directions of all solutions, the wobble, the flash test in the body frame |
| `plots/10_two_night_model.png` | both light curves with the model, residuals, share of each part |
| `plots/11_corner_attitude.png` | corner plot of the attitude, solutions A and C |
| `plots/12_corner_reflectance.png` | corner plot of the reflectances, solutions A and C |
| `plots/13_pole_posterior.png` | direction of the angular momentum: all five solutions and those of 12-19 alone |
| `tumbling_3d.html` | interactive: the body with its fitted reflectances and shadows, five solutions, both nights, light curve, residuals and 90 % band |

## Files

| | |
|---|---|
| `src/obs.py`, `src/fitarc.py`, `src/fit_orbit.py`, `src/fit_linked_tests.py` | astrometry and fits → `data/fit_novdec.npz`, `fit_jan.npz`, `fit_linked.npz` |
| `src/force.py`, `src/fastprop.py`, `src/dyn.py`, `src/dyn2.py` | force models (`dyn*.py`, `orbit_diag.py`, `bgtle.py` are from Change3) |
| `src/build_bg_eph.py` | Bill Gray TLEs → `data/bg_eph_1h.npy`, `data/ibex_eph_1h.npy` |
| `src/predict.py`, `src/predict_tests.py` | ensemble → `data/ensemble.npz`, `data/nominal_pred.npz`, `data/predict_tests.npz` |
| `src/analysis.py` | `data/traj_2026.npz`, `unified_1h.npz`, `per_rev.csv`, `perigees_2026.csv`, `lunar_passes.csv`, `ensemble_stats.npz` |
| `src/plot_orbit.py` | plots 01–06 |
| `src/tumble.py` | body, shadowing, rigid-body rotation, photometry reduction and geometry |
| `src/fit_tumble.py periods / spin / wobble / physical` | `data/lc_periods.npz`, `lc_flashes.csv`, `tumble_spin.npz`, `tumble_wobble.npz`, `tumble_physical.npz` (`TUMBLE_FRONT_MAX=0.12 … spin` → `tumble_spin_darkfront.npz`) |
| `src/tumble_final.py`, `src/area_year.py`, `src/inertia_estimate.py` | `data/tumble_solutions.csv`, `tumble_final.npz`, `area_year.log`, `inertia_estimate.log` |
| `src/plot_tumble.py`, `src/build_viewer.py` (+ `src/viewer_template.html`) | plots 07–09; the page of 2026-12-20 (would overwrite `tumbling_3d.html`) |
| `src/run_inversion.sh` | the whole two-night inversion, about 45 min on 8 cores (`emcee` and `corner` needed) |
| `src/make_structure.py`, `src/prepare_nights.py`, `src/inertia_prior.py` | `data/structure.json`, `lc_night1.npz`, `lc_night2.npz`, `inertia_prior.npy` |
| `src/photomodel.py`, `src/invert.py` | body, shadows, BRDF; brightness tables, rigid-body motion, bounded reflectances |
| `src/search_*.py`, `src/rank_search.py`, `src/refine_modes.py`, `src/collect_modes.py`, `src/prepare_posterior.py`, `src/select_final.py` | searches, noise model → `data/search/`, `data/noise_model.json`, `data/inversion_modes.json` |
| `src/posterior.py`, `src/run_chains.sh`, `src/merge_chains.py` | chains → `data/posterior_*.npz` |
| `src/results.py`, `src/checks.py`, `src/noise_check.py`, `src/calibration.py` | `data/posterior_summary.json`, `data/checks.json`, ranking and known-answer test |
| `src/plot_inversion.py`, `src/build_viewer3d.py` (+ `src/viewer3d_template.html`) | plots 10–13, `tumbling_3d.html` |
| `src/test_photomodel.py`, `src/test_posterior.py`, `src/test_viewer.py` | tests |
| `src/hpop_check.py` | `data/hpop_check.log` |
| `src/build_report.py`, `report/*.md` | `docs/index.html`, `docs/plots/`, `docs/tumbling_3d.html` |

Run everything from the project folder with `~/.venvs/astro313/bin/python`. Logs of each step are in `data/*.log`.
The repository leaves out the binary products (`data/*.npy`, `data/*.npz`), which the scripts rebuild, and the raw photometry
table (`photometry/`).
