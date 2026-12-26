# Spektr-R: a ten-metre dish tumbling beside a lunar resonance

*Orbit evolution, outlook and tumbling state of 2011-037A (Spektr-R / RadioAstron, NORAD 37755) · orbit of 2026-12-19 · light curves of 2026-12-19 and 12-25 · report of 2026-12-26*

**Spektr-R, the 10-m space radio telescope that fell silent in January 2019, is still in its 9-day orbit between 8,500 and 340,000 km from the Earth, and it is not going to stay there.** In 2026 its eccentricity rose to 0.958 and its perigee fell to 8,543 km, the lowest since 2016, with no lunar flyby involved. Its period has stayed within 12 % of one third of a month for fifteen years, yet the orbit has never been locked to the Moon the way IBEX is: it sits in the chaotic layer of the 3:1 resonance. From the astrometry of November–December 2026 the orbit can be predicted to the end of 2028. After that, 305 trial orbits spread out. Over a century about half of them re-enter, four in ten leave the Earth–Moon system and a few hit the Moon; half are gone by 2037. Whether the first re-entries come as early as 2029 depends on one number, the radiation-pressure coefficient, and that number is set by how the spacecraft tumbles. Light curves of 2026-12-19 and 12-25 show how: the dish turns end over end, once every 107.80 s on the first night and every 106.96 s six days later, with a small wobble. A three-dimensional model with sourced dimensions reproduces both nights to about 0.05 and 0.15 magnitudes, and shows the Sun the same area that the orbit fit requires. Which way it turns, and about which axis of the body, the two nights do not settle.

Three kinds of evidence are kept apart below. **Published** means a paper or web page, cited by link. **This work** means numerical results computed in this project. **Inference** means a conclusion drawn here that no source states. Every orbit after 2026-12-19 is a prediction.

---

## 1. The object, the data and the orbit of 2026-12-19

Spektr-R was launched on 2011-07-18 into an orbit reaching almost to the Moon, so that its 10-m antenna and telescopes on the ground formed an interferometer up to 350,000 km long ([Kardashev et al. 2013](https://arxiv.org/abs/1303.5013)). The orbit evolves strongly under lunar and solar perturbations: during the mission the perigee ranged between about 7,000 and 80,000 km while the apogee stayed near 300,000–350,000 km ([Kardashev et al. 2013](https://arxiv.org/abs/1303.5013); [Zakhvatkin et al. 2018](https://arxiv.org/abs/1812.01623)). The spacecraft is a 10-m dish of 27 carbon-fibre petals around a 3-m solid mirror, with a focal container on six legs in front and an octagonal Navigator bus with two solar wings behind; it weighed 3,660 kg at launch ([RussianSpaceWeb](https://russianspaceweb.com/spektr_r_design.html)). It stopped answering commands on 2019-01-11 and the mission was closed that May ([Wikipedia](https://en.wikipedia.org/wiki/Spektr-R)). Since then it has been an uncontrolled object, picked up now and then by asteroid surveys.

| span | source (this work unless noted) |
|---|---|
| 2011-07-18 → 2026-01-01 | Bill Gray's orbit solutions (Project Pluto TLE archive), re-evaluated hourly |
| 2026-01-07 → 01-18 | 70 astrometric positions from 14 stations (NEOCP) |
| 2026-11-10 → 12-19 | 215 astrometric positions from 34 stations (NEOCP), plus 429 positions from the photometry frames of Dec 19, used as 17 normal points |
| 2026-12-19 17:05 → 19:55 UTC | 480 exposures of 20 s: the light curve |
| 2026-12-25 16:32 → 17:30 UTC | 379 exposures of 8 s: the second light curve |
| 2026-12-19 → 2126 | 305 predicted orbits |

**The orbit now** (this work). The fit uses the Earth's gravity field to degree 4, the Moon, the Sun, Venus and Jupiter, and radiation pressure with the Earth's shadow.

| epoch 2026 Dec 19.0 TT | value |
|---|---|
| positions / residual | 232 / 1.15″ rms (0.81″ per coordinate) |
| area-to-mass ratio (Cr·A/m) | 0.01686 ± 0.00008 m²/kg |
| a, e | 185,312 km, 0.82418 |
| i / Ω / ω (equator) | 29.08° / 129.84° / 180.34° |
| perigee / apogee radius | 32,582 km / 338,042 km |
| period | 9.189 d |

- **Radiation pressure is measured.** Without it the residuals are eight times larger.
- **The Earth's uneven gravity matters.** With only the oblateness term the same data fit to 1.68″ and give a different area-to-mass ratio (0.0159). The perigees of this arc are at 23–34 thousand km.
- **Three independent codes agree** from this state: this project's two propagators to 15 km after two years, and the HPOP propagator, written separately with another gravity model, to 5 km after one year and 113 km after two.

## 2. 2026: the deepest perigee in ten years

![Orbit evolution in 2026](../plots/02_orbit_2026.png)
*Osculating elements through 2026 from one trajectory fitted to both arcs of astrometry (shaded). Dots are perigees.*

The January and the November–December positions are eleven months and 39 revolutions apart. The December orbit alone, carried backwards through all 39 perigees, lands 0.11° from the January positions; a single trajectory fitted to both arcs leaves 6.5″ (this work). That trajectory is the record of the year:

| | January | late July | December |
|---|---|---|---|
| eccentricity | 0.77 | **0.958** | 0.824 |
| perigee radius | 40,110 km | **8,543 km** (2026-07-28 16:17 UTC, 9.55 km/s) | 32,580 km |
| inclination to the equator | 87° | 1° | 29° |
| inclination to the Moon's orbit plane | 66° | 20° | 53° |
| node on the equator | 316° | 300° → 140° | 130° |

- **No flyby did this.** The closest lunar pass of 2026 was 74,922 km on February 1, the closest since launch but far outside the Moon's Hill sphere. The eccentricity and the inclination to the Moon's plane exchanged at nearly constant √(1−e²)·cos I (0.25–0.43), and the argument of perigee in the Moon's plane passed 90° at the peak: the pattern of a Kozai–Lidov cycle driven by the Moon and the Sun (inference).
- **Seven perigees were below 10,200 km**, between June 22 and September 18. At 2,165 km altitude the spacecraft passed through the inner radiation belt at 9.5 km/s, far above any drag.
- **It is the seventh such cycle since launch.** Perigee minima came 2.2–2.5 years apart: 8,800 km (2014), 8,083 km (2016), 10,560 km (2018), 13,284 km (2020), 16,100 km (2022), 13,900 km (2024), 8,543 km (2026). The first three happened under control.
- **The year does not fit one radiation-pressure law.** The single trajectory needs a year-average area-to-mass ratio of 0.0146–0.0151, 11–13 % below the December value, and still misses the noise level by a factor of six. A fuller gravity field does not help. The pressure on a tumbling dish probably changed through the year (inference; section 8).

![Trajectory in 2026](../plots/03_trajectory_2026.png)
*The 2026 trajectory in inertial space and in the frame that turns with the Moon. The orbit plane swings through the equator in mid-year.*

## 3. Fifteen years beside the 3:1 resonance

![Orbit 2011–2032](../plots/01_orbit_2011_2032.png)
*One point per revolution. Blue: Bill Gray's solutions. Yellow: 2026, this work. Red: prediction, with the 5–95 % band of the ensemble.*

A satellite with a period of one third of a sidereal month, 9.107 days, meets the Moon in the same three places over and over. If its apogees avoid those places it is protected; this is the 3:1 lunar resonance, used on purpose by IBEX since 2011 ([McComas et al. 2011](https://doi.org/10.1029/2011SW000704)). Spektr-R's period has stayed between 8.1 and 10.4 days through 620 revolutions, and its long-term mean, 9.08 days, is the resonant period to 0.3 % (this work). But it is not locked:

| span | revolutions | mean period (range) | drift of the 3:1 angle |
|---|---|---|---|
| 2011-07 → 2016-07 | 214 | 8.59 d (8.23–9.12) | −12.2 turns |
| 2016-08 → 2018 | 97 | 9.04 d (8.24–10.15) | −0.7 |
| 2019 → 2025-07 | 253 | 9.53 d (8.28–10.17) | +11.6 |
| 2025-08 → 2026-12 | 56 | 8.99 d (8.23–10.07) | −0.7 |
| 2027 → 2029, predicted | 119 | 9.27 d (8.14–10.37) | +2.1 |

- For five years it ran slightly fast (8.6 d, inside the resonance), and after 2019 for six years slightly slow (9.5 d, outside). Until January 2019 the spacecraft was manoeuvring, so only the second episode is natural motion.
- Since August 2025 the period crosses 9.107 d several times a year, and the prediction keeps doing so. This is the chaotic layer around the resonance, where an orbit neither settles nor leaves (inference).

![The 3:1 resonance against IBEX](../plots/04_resonance_3to1.png)
*Spektr-R and IBEX in the same diagnostics. Right: the two orbits in the frame turning with the Moon.*

**IBEX is what a lock looks like** (this work, from Bill Gray's solutions for 2018–2025). Its period averages 9.09 d and never leaves 8.8–9.4 d. Its apogee is never within 36° of the Moon's direction. The resonant angle stays within 0.4 turn in eight years, and no lunar pass comes inside 252,000 km. In the turning frame it draws three fixed lobes. Spektr-R draws a rosette that fills the whole circle, and its lunar passes reach 75,000 km now and 63,000 km from 2028.

## 4. How far the orbit can be predicted

![Predictability](../plots/06_predictability_2027_2031.png)
*305 predicted orbits. Top: spread of the apogee times, and the difference between two force-model codes started from the same state. Middle: closest Moon distance each revolution. Bottom: perigee radius.*

The prediction is an ensemble (this work): the fitted orbit, four variants of the fit, and 300 orbits drawn from the fit's uncertainty (0.37 km and 2.3 mm/s). Each drawn orbit also gets its own area-to-mass ratio, scattered by 10 %, because section 2 shows that the ratio has already changed by more than that within a year.

- **2027 and 2028 are one orbit.** Perigee stays above 30,700 km in 2027 and comes down to 14,490 km in 2028, the same in all 305 orbits to ±14 km. The apogee time is uncertain by 2 minutes at the start of 2028 and by 2 hours at the start of 2029.
- **The Moon then takes over.** Passes at 63,100 km (2028-02-10), 63,700 km (2028-10-14) and 64,600 km (2029-01-31) graze the Hill sphere, and each one multiplies the differences between the orbits. By mid-2029 the apogee time is uncertain by half a day.
- **The limit is the radiation pressure, not the mechanics.** Orbits whose area-to-mass ratio is within 3 % of the fitted value stay five to six times closer together than the full set. The force models agree far better than either.

## 5. Outlook: re-entry, escape, or the Moon

![Fate of 305 orbits](../plots/05_fate_2026_2126.png)
*Top: what has happened to the 305 orbits by each year, and how long they stay in the 3:1 zone. Bottom: the lowest perigee of 2029–30 against the area-to-mass ratio; perigee histories; the shares under other assumptions.*

Each orbit was followed for a hundred years, or until it re-entered (perigee below 120 km), struck the Moon, or passed 3 million km from the Earth (this work).

| by | re-entered | left the Earth–Moon system | hit the Moon | gone |
|---|---|---|---|---|
| 2030 | 8.9 % | 0 | 0 | 9 % |
| 2033 | 28.9 % | 2.0 % | 0.7 % | 31 % |
| 2036 | 37.0 % | 8.9 % | 1.3 % | 47 % |
| 2041 | 43.3 % | 23.0 % | 2.0 % | 68 % |
| 2051 | 48.2 % | 35.4 % | 2.3 % | 86 % |
| 2126 | 53.4 % | 43.0 % | 3.0 % | 99.3 % |

- **It will not last.** Half of the orbits are gone by 2037 and nine in ten by 2055. Two of 305 are still circling the Earth in 2126.
- **The 2029 perigee is the first branch point.** With the fitted area-to-mass ratio (0.0169 m²/kg) the next deep minimum is 11,100–13,100 km. With a ratio 5–18 % lower (0.0138–0.0160) it is below 1,500 km altitude, and 27 of those 83 orbits re-enter between July 2029 and August 2030. The 2026 year-average ratio lies inside that band. More precise astrometry now would not settle this; following the ratio through 2027–28 would.
- **The resonance does not protect the perigee.** The orbits stay in the 3:1 zone for a median 5.9 years (2.8–32 years for 5–95 %). Of the 163 that re-enter, 150 do so while still in the zone: the eccentricity cycle brings them down. All 131 that escape leave the zone first, through lunar passes, a median five years before they are gone.
- **A single orbit after 2029 is one draw.** Running the same 305 orbits twice changes the fate of four in ten, because differences at the level of rounding grow a hundredfold each year; the shares move by two points.
- **How firm the shares are.** Halving the integration step, scattering only the states or only the area-to-mass ratio, and narrowing its scatter to 3 % give 43–59 % re-entry and 39–54 % escape. Dropping the Earth's tesseral gravity or all of its oblateness moves the shares by 10–15 points, so those terms belong in the calculation.

## 6. The light curves: two periods, and a spin that changed

![Light curve](../plots/07_lightcurve_2026-12-19.png)
*Top: 480 exposures of 20 s. Middle: the curve folded on 107.804 s, and the flashes in rotation phase against wobble phase. Bottom: periodograms and the search for the second period.*

On 2026-12-19 the spacecraft was 310,000 km away at a phase angle of 53.6° and was followed for 2 h 50 min with a 28-cm telescope: 480 exposures of 20 s, one every 21 s, 429 of them usable (this work). It varied between magnitude 13.5 and 16.4.

- **Rotation period 107.804 ± 0.001 s.** Five exposures cover one rotation with 2.9 s to spare, so the samples drift through all rotation phases every 64 minutes and the folded curve is densely covered. The alias periods allowed by the sampling (26.05 s and 17.56 s) fit much worse, and neither could keep a 2.5-magnitude amplitude through 20-s exposures.
- **A smooth double wave.** Each rotation has a bright maximum (13.85 mag) and a faint one (15.1 mag), with minima near 16.4 and 16.1 mag. It repeats to a few per cent over 94 rotations.
- **Flashes that skip rotations.** Sixty exposures stand more than 4σ above the smooth curve. They fall at three fixed rotation phases, but only in some rotations. The largest group (A) returns in the pattern 2, 4 … 22, 24, 29, 31 … 42, 44, 49, 51: every twenty rotations. A body turning steadily about one axis shows the observer the same sequence every turn and cannot do that.
- **Wobble period 718.5 ± 1.5 s.** The smooth curve itself is modulated at this period (its two-period description improves χ² from 886 to 531), and twenty rotations equal three such periods. The spacecraft is in free precession: a true tumbler, though a gentle one.
- The brightest flash averages 18.6 m² of extra reflecting area over 20 s. For a glint lasting a fraction of a second that is magnitude 9–10, which a few hundredths of a square metre of flat mirror-like surface can give at this distance.

**Six days later the spin was faster.** On 2026-12-25 the spacecraft was followed for 58 minutes with 379 exposures of 8 s (299,000 km, phase angle 38.7°). The rotation period was **106.963 ± 0.010 s**, 0.84 s shorter than on 12-19 (this work). Fourier series, phase dispersion, template timing and a Gaussian process agree on it. It is not a sampling alias: no single period fits both nights. Light travel time and the changing viewing direction are about a thousand times too small.

## 7. A three-dimensional model: the dish flips end over end

![Both light curves and the model](../plots/10_two_night_model.png)
*Top: both nights folded on their periods, with the best fit (red) and the solution that respects the mass budget (white); yellow rings are flashes, which were not fitted. Middle: residuals, and what each part of the spacecraft contributes. Bottom: six rotations.*

The model (this work) is built from published dimensions and engineering drawings: the 10-m dish, its gold-film back, the focal container, the bus, two solar wings of 26 m² with a 17-m span, white panels and the 1.5-m antenna. Ten materials each have a matte and a glossy reflectance. Every part shadows and hides the others, and the body moves as a free rigid body with one angular-momentum direction for both nights. The wing angle and the antenna's pointing at the loss of contact are not published, so they are left free.

- **The dish flips end over end.** Its axis lies 80–84° from the line of the angular momentum. The bright maximum is the front of the dish, the faint one its back, and the minima are the dish edge-on.
- **The front is darker than new aluminium.** The front reflects 0.28–0.32 of the light and the back 0.13–0.20 (medians of five solutions). An aluminium-coated surface like this one would be expected at 0.45–0.80 when new (inference).
- **The wobble is a few degrees.** The turning axis swings 2–5° from its mean direction.

![Direction of the angular momentum](../plots/13_pole_posterior.png)
*Posterior of the angular-momentum direction for each solution. Crosses: solutions from 12-19 alone, now superseded.*

**What two nights fix, and what they do not.** The first report offered three possible poles from one night. None of them predicts the second night. Three new solutions fit both nights equally well: RA 13°, Dec −17°; the same line with the opposite sense of rotation, RA 192°, Dec +17°; and RA 8°, Dec +28°. So the right ascension of the axis line is known to about ten degrees and the declination is not. The sense of rotation stays open because each light curve looks almost the same played backwards.

![Corner plot of the attitude](../plots/11_corner_attitude.png)
*Joint posterior of the attitude: best fit (blue) and mass-budget solution (red). Numbers are medians with 1σ ranges.*

**A conflict that is still open.** The best fits turn about an axis 15–36° from the solar-wing axis. With its 17-m wings an intact spacecraft has its largest moment of inertia about an axis near Z, perpendicular to both dish axis and wings, and only that turn is steady with a small wobble (inference: the internal mass split is assumed). A model held to it reproduces the curves less well; its log-likelihood is 18–22 lower. But the flashes speak for it. They were not fitted, and only in this motion do both groups of flashes follow fixed directions of the body: 18 of 22 and 28 of 32 flash exposures, against 9 of 59 and 3 of 54 quiet ones. The difference between the two hangs on a few square metres of small panels that are seen while the dish is edge-on. Their finish is poorly known.

![Corner plot of the reflectances](../plots/12_corner_reflectance.png)
*Joint posterior of the reflectances. The matte and glossy parts of one surface trade against each other; their sum is better known.*

The five solutions can be watched in the [interactive 3D view](tumbling_3d.html): the spacecraft with its fitted reflectances and shadows on either night, seen from the telescope, from the Sun or along the angular momentum, with observed and modelled light curves running alongside.

## 8. Where the orbit and the attitude meet

- **Two measurements of one area agree.** The orbit fit gives Cr·A = 56–62 m² (area-to-mass ratio times a mass of 3,300–3,660 kg). The five solutions show the Sun 56–62 m² on 2026-12-19 (this work).
- **Sunlight could change the spin, but the model does not show how.** The faster rotation needs a mean torque of 2.2·10⁻⁵ N m along the angular momentum, about 5 % of the published peak of the radiation torque. The model body receives at most a seventh of that along its axis. Gravity at the perigee of 2026-12-22 averages out over each rotation. The cause is open.
- **The axis itself moves.** In the model, sunlight turns the angular momentum by 0.1–0.3° a day. Over a year that can be tens of degrees, so the 11–13 % lower radiation pressure of 2026 cannot be tested with a fixed axis.
- **The 2029 question is an attitude question.** Section 5 shows that a 5–18 % lower radiation pressure sends the 2029 perigee into the atmosphere's reach. The sunlit area of a dish that flips end over end depends on where its angular momentum points relative to the Sun.

## 9. What remains open, limits and method

**Open**
- The sense of rotation, the declination of the axis and the turning axis in the body: a third night with a different Sun–spacecraft–observer plane would separate the solutions.
- What sped up the rotation between 12-19 and 12-25.
- Why no constant radiation-pressure coefficient fits 2026.
- The area-to-mass ratio in 2027–28, which decides whether 2029 can bring re-entry.
- Where the escaping orbits go: their return from solar orbit was not followed.

**Limits**
- History before 2026 is Bill Gray's orbit, re-evaluated but not re-fitted.
- Radiation pressure in the prediction is a constant coefficient per orbit; no atmospheric drag; gravity field to degree 4.
- The tumbling model rests on two nights. The inertia tensor, the back of the wings and the final antenna pointing are not published. The quoted ranges hold within each solution and assume the shape model is right.
- Shares of outcomes are counts in one ensemble of 305 orbits (±3 points) under these models.

**Method in one paragraph.** Orbits were fitted by least squares with weights of 0.5″ and 1 s of timing per position. The year 2026 was integrated with a precise model, the ensemble with a compiled one that agrees with it to 15 km after two years. The light-curve model was searched from several thousand starting points and sampled with Markov chains; model error that repeats from turn to turn is part of the noise, and simulated data with a known answer were recovered.

*Data: MPC / NEOCP astrometry, Bill Gray / Project Pluto orbit solutions, JPL DE440. Figures and analysis: Mickey.*
