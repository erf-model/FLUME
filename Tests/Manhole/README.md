# Flow out of a surcharged manhole: the CO-UDlabs rig

## Purpose

A validation of the exchange by head between the drainage network and the
surface (`flume.sewer.exchange = head`) against laboratory measurements.

The rig is the 1:6 scale pipe, manhole and floodplain of the University of
Sheffield. A pump feeds the pipe with Q3. A valve on the downstream pipe
cuts its flow to Q4. The pipe then surcharges, and Qe = Q3 - Q4 leaves
through the manhole onto the floodplain. On some tests water also flows
over the floodplain (Q1). Every test is steady.

The case uses the tests with no grate on the manhole:

| Series | Tests | Surface inflow | Used for |
| --- | --- | --- | --- |
| NG_NSF | 46 | none | **the fit** of two coefficients |
| NG_SF | 12 | Q1 = 2.18 l/s | **prediction**, with the fitted coefficients |

The rig is modelled whole. SWMM routes the pipe; FLUME carries the
floodplain. The manhole is a SWMM bottom orifice from the manhole junction
to an outfall at the rim, in the floodplain cell over the manhole. The
outfall takes the level of that cell as its stage. Two coefficients are
fitted on NG_NSF, then held for NG_SF:

- `C`, the discharge coefficient of the orifice;
- `K`, the entry loss of the downstream pipe (SWMM `[LOSSES]`), which sets
  the head in the manhole above the downstream pressure.

The surface depth over the manhole is FLUME's own. It is not taken from
the measurements.

## Files

| File | What it is |
| --- | --- |
| `manhole_ng.csv` | The NG_NSF and NG_SF tests of `combination.xlsx` (Data and acknowledgements): Q3, Q4, Q1 and Q2 in l/s, the surface depth and the pressure heads upstream and downstream in mm. Q1 and the depth of NG_NSF are written as 0 (the sheet holds the placeholder 0.1). |
| `extract_manhole.py` | Writes `manhole_ng.csv` from `combination.xlsx`. Needs openpyxl. |
| `prepare_manhole.py` | Writes the SWMM network `rig.inp` of each test, its `case.inputs` and, with surface inflow, `q1.txt`. Options `--coefficient` and `--loss`; the defaults are the fitted values. |
| `inputs_manhole` | The deck: the floodplain on 41 x 20 cells of 0.2 m, exchange by head. |
| `nodes_manhole.txt` | The nodes on the surface: the junction P1 at the upstream transducer (for its head only), the manhole junction M and its rim outfall MT. |
| `run_manhole.py` | Runs the tests in FLUME and writes `results.csv` and a table. With `--fit`, fits `C` and `K` on NG_NSF first. |
| `check_manhole.py` | The check of the CTest runs. |
| `check_manhole_inputs.py` | Checks that the networks of `ctest/` are those `prepare_manhole.py` writes, and that the keys `ManholeTests.cmake` gives each test (`mh_keys`, and `mh_bc_keys` with surface inflow) are those of the `case.inputs` it writes, with `flume.stop_time` of `inputs_manhole`. |
| `ctest/` | The networks of the four CTest runs, written by `prepare_manhole.py`. |
| `ManholeTests.cmake` | The CTest entries. |

### How the case is built

- **Floodplain.** 8.2 m by 4 m, slope 1/1000 along x, Manning n = 0.009
  (Rubinato et al. 2017). The surface inflow enters on the upstream side
  (x = 0); the downstream side is open. Without surface inflow the upstream
  side is a wall.
- **Manhole.** 0.24 m across, its rim 0.478 m above the pipe invert, 4.3 m
  from the downstream end (Fig. 1 of the data report, drawn not to scale):
  x = 3.9 m. The floodplain cell over it, (19, 9), is 0.04 m2; the manhole
  is 0.045 m2. With 20 cells across, the cell is centred 0.1 m off the
  centre line. The bed there is 0.4779 m, 0.1 mm under the rim.
- **Grid.** The manhole outflow enters this one cell, so the depth over the
  manhole is a mound of the size of a cell. On cells of 0.1 m the depth over
  the manhole is about 40 % higher and Qe 4 to 17 % lower (NG_3_SF 2.457
  l/s, NG_42_NSF 5.071 l/s, with the same coefficients). The fitted `C` and
  `K` hold for cells of 0.2 m, about the area of the manhole; they were not
  fitted again on 0.1 m.
- **Pipe.** 75 mm, Manning n = 0.009 (assumed). The pump inflow enters at
  P1, 0.35 m upstream of the manhole centre, where the upstream transducer
  is. The pipe ends 0.52 m downstream of the centre, at the downstream
  transducer (Rubinato et al. 2018), in an outfall held at the measured
  downstream pressure head. The pressure heads are taken from the pipe
  invert.
- **Run.** 120 s; SWMM steps of 0.01 s. Qe is the mean flow out of the
  manhole orifice over the last 30 s. For the tests with Qe of 1 l/s or
  more, the means over 60 to 90 s and over 90 to 120 s differ by less than
  0.5 %, and a run of 360 s moves the CTest values by 0.45 % or less
  (NG_3_SF 2.647 l/s against 2.659 l/s). The flow into the manhole of NG_SF tests 8 to 13 is
  still growing: -0.160 l/s at 120 s, -0.183 l/s at 360 s.
- **Storage at the junctions.** SWMM gives each junction its default
  `MIN_SURFAREA`, 1.167 m2, about 26 times the manhole. The volume of the
  change of head at M is then not booked as storage, and SWMM reports a
  continuity error of -4.5 to +5.7 %. At the end of the run the flows of
  the links at M balance to 0.011 l/s or better, so Qe is not affected; the
  larger storage slows the approach to the steady state.

### The fit

`run_manhole.py --fit` runs the 46 NG_NSF tests on a grid of `C` from
0.060 to 0.090 by 0.005 and `K` from 0 to 1 by 0.2, then on a grid of half
and a quarter of those steps around the best pair. It keeps the pair of
least root mean square error in Qe:

| | `C` | `K` | RMS error in Qe, NG_NSF |
| --- | --- | --- | --- |
| First grid | 0.075 | 0.2 | 0.377 l/s |
| **Second grid** | **0.0725** | **0.25** | **0.340 l/s** |

`C` = 0.0725 is inside the point-wise range 0.062 to 0.074 of Rubinato et
al. (2022) for the same manhole. A first estimate from a steady model with
no surface depth gave `C` = 0.065 and `K` = 0.194; with FLUME's surface
depth over the manhole the RMS error of that pair is 0.519 l/s.

## Data and acknowledgements

The measurements are from

> K. Brazier, J. Shucksmith and A. Nichols (University of Sheffield),
> *Investigating geometrical effects on hydraulic energy losses during
> sewer to surface flow interactions during urban floods*, data set
> CoUDlabs_WP8_T811_UOS_001, Zenodo, <https://doi.org/10.5281/zenodo.10683906>.
> Licence: Creative Commons Attribution 4.0 International (CC BY 4.0).

The work was part of the Co-UDlabs project, which received funding from
the European Union's Horizon 2020 research and innovation programme under
grant agreement 101008626. Thanks to K. Brazier, J. Shucksmith and
A. Nichols for publishing these measurements openly, and to the Co-UDlabs
project.

`manhole_ng.csv` redistributes the numbers of two sheets of the record's
`combination.xlsx` (NG_NSF and NG_SF), unchanged except for the
placeholders above, under the same licence. To write it again, download
`combination.xlsx` from the record into a directory of its own and run
`extract_manhole.py` on it with `python3 -I`. The other sheets (seven
grates), the raw time series (`raw_data.zip`) and the report are not
redistributed.

The rig's geometry is from the data report and from

- M. Rubinato, R. Martins and J. Shucksmith (2018), Quantification of
  energy losses at a surcharging manhole, *Urban Water Journal* 15(3),
  234–241, <https://doi.org/10.1080/1573062X.2018.1424217> (CC BY): the
  transducer positions and the rim height;
- M. Rubinato, R. Martins, G. Kesserwani, J. Leandro, S. Djordjević and
  J. Shucksmith (2017), Experimental calibration and validation of
  sewer/surface flow exchange equations in steady and unsteady flow
  conditions, *Journal of Hydrology* 552, 421–432,
  <https://doi.org/10.1016/j.jhydrol.2017.06.024> (CC BY 4.0): the
  floodplain roughness.

The point-wise coefficients quoted above are from M. Rubinato, L. Helms,
M. Vanderlinden, J. Hart and R. Martins (2022), Flow exchange, energy
losses and pollutant transport in a surcharging manhole linked to street
profiles, *Journal of Hydrology* 604, 127201,
<https://doi.org/10.1016/j.jhydrol.2021.127201> (CC BY). No figure or text of these
papers is used.

The pipe network is routed by EPA SWMM 5.2.4, which is public domain.
Thanks to its authors and to the U.S. Environmental Protection Agency; its
use here does not imply endorsement by the EPA.

### What the data hold, as read

- The sheets give time averages over about 180 s of each test.
- The report states surface inflows of 10 and 5 l/s; the NG_SF sheet holds
  2.18 l/s for every test. The case uses the sheet.
- The surface depths of the NG_SF sheet (4 to 7.5 mm) are readings of the
  surface transducer P07 with an offset; some sheets of other grates hold
  negative depths. They are not compared.
- For NG_SF tests 8 to 13, Q1 and Q2 agree to 0.04 l/s, so the surface
  balance gives Qe of about 0, while the pipe balance gives 0.18 to
  0.39 l/s.
- The flow meters are within 2.5 % (Rubinato et al. 2018). Taken as
  independent errors on Q3 and Q4 (root sum of squares), this is 0.27 to
  0.36 l/s on Qe over the tests; the band of the CTest checks is 0.35 l/s.
- The titles of two sheets of other grates (G4_NSF, G6_SF) name another
  grate. Those sheets are not used.

## How to run

With a build that has `-DFLUME_WITH_SWMM=ON`, from the repository:

```bash
python3 Tests/Manhole/run_manhole.py <build>/flume Tests/Manhole/manhole_ng.csv <work directory> -j 8
```

The 58 runs take about 25 s on 8 cores (Apple M-series, Release). To fit
again (67 grid points, about 28 min):

```bash
python3 Tests/Manhole/run_manhole.py <build>/flume Tests/Manhole/manhole_ng.csv <work directory> --fit -j 10
```

## Expected Results

From the runs of 30 November 2026, with `C` = 0.0725 and `K` = 0.25. Qe
error is the model less the measurement:

| Series | Tests | Mean error, l/s | RMS error, l/s | Largest error, l/s | Within 0.35 l/s |
| --- | --- | --- | --- | --- | --- |
| NG_NSF, Qe of 1 l/s or more (fit) | 39 | +0.033 | 0.321 | -0.651 | 25 |
| NG_NSF, Qe below 1 l/s (fit) | 7 | -0.409 | 0.428 | -0.593 | 1 |
| **NG_SF, Qe of 1 l/s or more (prediction)** | **6** | **+0.149** | **0.251** | **+0.379** | **5** |
| NG_SF, Qe below 1 l/s (prediction) | 6 | -0.438 | 0.443 | -0.554 | 1 |

The predicted tests one by one:

| Test | Qe measured, l/s | Qe FLUME, l/s | Depth over the manhole, mm |
| --- | --- | --- | --- |
| NG_1_SF | 1.667 | 1.450 | 14.7 |
| NG_2_SF | 2.207 | 2.198 | 18.5 |
| NG_3_SF | 2.434 | 2.659 | 20.7 |
| NG_4_SF | 2.447 | 2.747 | 21.1 |
| NG_5_SF | 2.447 | 2.826 | 21.4 |
| NG_6_SF | 2.704 | 2.921 | 21.8 |
| NG_8_SF to NG_13_SF | 0.178 to 0.394 | -0.160 | 2.5 |

What the runs show:

- **Where the manhole surcharges well, the prediction holds.** For the six
  NG_SF tests with Qe from 1.7 to 2.7 l/s, FLUME is within -13 % to +16 %
  of the measurement, five of six within the flow meters' 0.35 l/s. The
  surface inflow raises the depth over the manhole and lowers Qe; the model
  carries that through FLUME's surface depth, with no coefficient changed.
- **Where Qe is small, the model gives none.** The head in the manhole is
  the downstream pressure head plus `K` times the velocity head plus the
  friction of the 0.52 m of pipe (0.03 to 0.04 m). In the seven NG_NSF
  tests with Qe below 1 l/s, the downstream head is 0.33 to 0.39 m and this
  sum stays at or below the rim: no flow leaves. `K` is thus a lumped loss
  tied to the assumed pipe roughness.
  In the rig, water leaves at 0.15 to 0.6 l/s. In NG_SF tests 8 to 13 the
  model takes 0.16 l/s from the surface into the manhole, the weir law of
  SWMM's orifice, while the pipe balance shows 0.18 to 0.39 l/s out (and
  the surface balance about 0). That inflow is SWMM's weir law, which does
  not depend on `C`.
- **At the switch between the orifice and the weir law, the flow
  alternates.** SWMM applies Villemonte's correction to the submerged weir
  only below a ratio of 1 (`link.c`), so the flow jumps by about 20 % there.
  In NG_1_SF and NG_29_NSF to NG_32_NSF, Qe alternates between the two laws
  every few SWMM steps (1.22 to 1.49 l/s in NG_30_NSF). The 30 s mean is the
  same with SWMM steps of 0.005 s, but lies between the two values; part of
  the -13 % of NG_1_SF comes from this. The CTest runs are not among these
  tests.
- **One head in the manhole cannot hold the upstream pressure too.** The
  head at P1, 0.35 m upstream, is within 0.07 m of the measurement in the
  surface-flow tests, and 0.02 to 0.13 m above it in the NG_NSF tests with
  the largest Qe. In those tests the measured head downstream is above the
  head upstream: the pressure recovers as the flow slows past the manhole.
  SWMM gives the junction one head, with no balance of velocity heads
  between the pipes that meet there, and cannot show this.
  The upstream pressure is reported, not fitted.

## CTest

`ManholeTests.cmake` registers, with the labels `swmm` and `regression`:

| Test | Kind | Measured Qe, l/s | Expected Qe, l/s |
| --- | --- | --- | --- |
| `sewer_manhole_NG_2_SF` | prediction | 2.207 | 2.198 |
| `sewer_manhole_NG_3_SF` | prediction | 2.434 | 2.659 |
| `sewer_manhole_NG_6_SF` | prediction | 2.704 | 2.921 |
| `sewer_manhole_NG_42_NSF` | fit | 5.257 | 5.331 |
| `sewer_manhole_NG_3_SF_boxes_8_np3` | as `NG_3_SF`, 3 ranks, boxes of 8 cells | 2.434 | 2.659 |
| `sewer_manhole_inputs_current` | the networks of `ctest/`, and the keys of `case.inputs` against those the tests give | | |

Each run takes about 1.3 s. `check_manhole.py` asks for Qe within 0.35 l/s
of the measured value and within 1 % of the expected value. The run must
also close FLUME's water balance (`Tests/run_case.py`).

Each check was shown to fail with a one-line change:

| Change | Fails |
| --- | --- |
| `Qcoeff` of `ctest/NG_3_SF/rig.inp` 0.0725 to 0.095 | `sewer_manhole_NG_3_SF` (Qe 3.043, off the measurement and the expected value), `sewer_manhole_inputs_current` |
| `Qcoeff` 0.0725 to 0.055 | `sewer_manhole_NG_3_SF` (Qe 2.261: within the band of the measurement, off the expected value), `sewer_manhole_inputs_current` |
| The network created only with inlets (`Source/FLUME_Source.cpp`) | the five runs, `abort_sewer_exchange_head_nothing_coupled` |
| The inlet check not relaxed for `head` (`Source/FLUME_Inputs.cpp`) | the five runs, `abort_sewer_exchange_head_nothing_coupled` |
| `flume.bc.in.side = xhi` in `prepare_manhole.py` | `sewer_manhole_inputs_current` |
| A boundary key in `case.inputs` that the tests do not give | `sewer_manhole_inputs_current` |
| `STOP` 120 to 150 s in `prepare_manhole.py` | `sewer_manhole_inputs_current` |

The second row shows the limit of the band: a coefficient 25 % lower stays
within the flow meters' uncertainty on that test. The expected value
catches it.
