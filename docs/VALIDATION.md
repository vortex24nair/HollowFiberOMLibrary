# Validation report (v0.3)

Every number below came from compiling and running the library in **OpenModelica 1.27.2** with the Modelica
Standard Library 4.0.0. Re-run everything with the scripts in `validation/` (instructions at the bottom).

"Blind" means that no parameter was fitted to the data being compared.

## 1. Membrane distillation: Hylle et al. (2023), *Energies* 16:3447, Tables 1 and 3: 14 runs, blind

Module: 19 polypropylene fibers, 0.51 m, shell 21 mm, lumen feed, counter-current, pure water. The fiber diameters
(1.8/2.7 mm) are inferred from the stated 0.45 mm wall, 0.2 um pores and 73 % porosity (Membrana Accurel PP S6/2).
Polymer conductivity 0.17 W/(m K) is assumed. Correlations: the paper's best combination (shell Nu3, tortuosity tau2,
parallel conductivity).

| | This library | Hylle et al. best model (fitted) |
|---|---|---|
| R^2 flux | **0.984** | 0.970 |
| R^2 feed outlet T | **0.977** | 0.976 |
| R^2 permeate outlet T | **0.967** | 0.951 |
| Mean flux error | 5.5 % | not reported |
| Mean outlet T error | 0.78 / 0.56 K | not reported |

v0.2 gave 0.958 and 5.7 %; v0.3 includes the sensible enthalpy carried by the vapour in the energy balance (about
2 % of the heat), which improves the permeate outlet temperature.

The measured temperatures are integers, so +-0.5 K of the remaining error is rounding.

## 2. Gas separation: polysulfone air-separation element, *Fibers* 7 (2019) 43, Table 3: 4 runs

Element: 8000 fibers, 155/230 um, 0.48 m, 2.75 m^2, bore feed, counter-current, 22 degC, permeate at 1 atm.

**Blind, from the element's pure-gas permeances (O2 80 L(STP)/(m^2 h bar), O2/N2 = 5.5):**

| dP bar | O2 in retentate, meas / model | Stage cut, meas / model | Permeate m^3/h, meas / model |
|---|---|---|---|
| 5 | 6.2 / 7.17 | 0.55 / 0.447 | 0.36 / 0.290 |
| 5 | 4.8 / 5.07 | 0.61 / 0.522 | 0.33 / 0.282 |
| 5 | 0.9 / 3.06 | 0.83 / 0.706 | 0.31 / 0.261 |
| 7 | 4.9 / 6.58 | 0.57 / 0.442 | 0.53 / 0.411 |

The model underpredicts permeation by about 20 %. The paper's own mixed-gas data show why: the selectivity in the
module is 3.6-4.2, not 5.5, so N2 permeates about 25 % faster than in the pure-gas test. That is a membrane effect
(typical of defects in an uncoated element), not a module-flow effect. Switching off the boundary layers changes
nothing (gas films are negligible here).

**Consistency check, with each run's mixed-gas permeance from Table 3:** runs 2 and 4 are reproduced almost
exactly (stage cut 0.614 vs 0.61 and 0.574 vs 0.57; permeate 0.332 vs 0.33 and 0.534 vs 0.53 m^3/h), run 1 within
6 %. Run 3 sits at the exhaustion cliff: the model gives stage cut 0.985 vs 0.83, its retentate is ill-conditioned,
and the stage-cut warning fires.

**Verification against an independent solution** (SciPy boundary-value solver, ideal gas, no films, no pressure
drop): co-current within 0.03 %, counter-current within 0.06 %.

## 3. Real-gas layer: Peng-Robinson vs CoolProp reference EOS

| Species | Points (gas phase, 280-400 K, 1-100 bar) | Max error Z | Max error fugacity coeff. |
|---|---|---|---|
| CO2 | 18 | 2.7 % (10 % at one near-critical point, Z = 0.25: warning) | 2.7 % |
| CH4 | 20 | 2.7 % | 3.9 % |
| N2 | 20 | 1.8 % | 2.3 % |
| O2 | 20 | 1.9 % | 2.5 % |
| H2O vapour (1-100 mbar) | 8 | 0.16 % | 0.16 % |

Effect in a module (`Examples.CO2CH4RealGas`, 30 bar): Peng-Robinson lowers the stage cut from 0.388 to 0.372 and
cools the retentate by 13 K (Joule-Thomson). The ideal-gas model cannot show either.

## 4. Vacuum dehumidification: Bui et al. (2022), via Oh et al. (2025) Table A2 / Fig. A4

Module: 496 fibers, 3/3.5 mm, 0.55 m, 3 m^2, 3395 GPU, selectivity 4240, 600 Pa vacuum, air 31.9 degC, 17.8 g/kg.

| Assumed air velocity (m/s) | Measured outlet w (g/kg) | Oh et al. model | This library |
|---|---|---|---|
| 0.25 | 2.1 | 3.1 | 1.58 |
| 0.5 | 4.5 | 4.7 | 3.01 |
| 0.75 | 5.8 | 5.8 | 4.10 |
| 1.0 | 6.9 | 6.9 | 5.12 |
| 1.5 | 7.7 | 7.9 | 7.01 |
| 2.0 | 8.6 | 8.7 | 8.55 |
| 2.5 | 9.7 | 9.5 | 9.75 |

Mean absolute error 0.90 g/kg (Oh et al.'s own model: 0.24 g/kg). The library covers the measured range
(1.6-9.8 vs 2.1-9.7 g/kg over 0.25-2.5 m/s).

**Correction to v0.2:** at 0.25 m/s the v0.2 counter-current solver did not converge (scaled residual 0.59 after
50 iterations; the warning was only in the log), so its 1.53 g/kg was not a solution. v0.3's solver converges at
every point (largest residual 8e-9). The example now uses 60 segments, where the 0.25 m/s point is grid-converged
to 0.6 % (1.58 at n = 60, 1.59 at n = 120). The air-separation runs were checked the same way: all converged in
v0.2 and v0.3 (residuals at most 3e-9), and their results are unchanged. **Caveat:** Fig. A4 does not say
which velocity belongs to which point, so the pairing above is assumed (increasing order). The mid-range gap of
1-2 g/kg may be partly due to that pairing. Values are digitized from the figure (+-0.1 g/kg).

## 5. Reverse osmosis: Sekino (1995), *Desalination* 100:85-97: 16 points, blind

Module: Toyobo HR8355 seawater module, from the paper's Table 3: 598,000 CTA fibers, 70/163 um, A = 2.89e-10 kg/(m^2 s Pa),
**B = 8.12e-10 m/s**, bundle 0.04/0.19 m x 0.99 m, tube sheet 0.07 m, 361 m^2. The feed flows radially outward
through the cross-wound bundle (`radialFlow = true`). Mass transfer comes from the paper's own correlation,
Sh = 0.048 Re^0.6 Sc^1/3 (Eq. 43). Bore pressure loss follows the Hermans/Orofino solution (Eqs. 5-8) per radial
ring, plus the tube sheet. Each point is run at the paper's recovery ratio by adjusting the feed flow. Nothing is
fitted. The measured points are digitized from Figs. 3b-6b (about +-0.03 x 1e-4 m^3/s and +-0.02 % salt passage).

| Fig. | C_F kg/m^3 | P_F MPa | T degC | Rc | Q_p meas / model (1e-4 m^3/s) | Salt passage % meas / model |
|---|---|---|---|---|---|---|
| 3b | 30 | 5.5 | 25 | 0.3 | 1.62 / 1.75 | 0.23 / 0.26 |
| 3b | 35 | 5.5 | 25 | 0.3 | 1.22 / 1.26 | 0.30 / 0.35 |
| 3b | 40 | 5.5 | 25 | 0.3 | - / 0.80 | 0.48 / 0.54 |
| 3b | 45 | 5.5 | 25 | 0.3 | 0.35 / 0.39 | 1.03 / 1.08 |
| 4b | 35 | 5.5 | 25 | 0.1 | 1.75 / 2.05 | 0.20 / 0.17 |
| 4b | 35 | 5.5 | 25 | 0.2 | 1.50 / 1.67 | 0.25 / 0.24 |
| 4b | 35 | 5.5 | 25 | 0.3 | 1.24 / 1.26 | 0.34 / 0.35 |
| 4b | 35 | 5.5 | 25 | 0.4 | 0.83 / 0.79 | 0.57 / 0.62 |
| 5b | 35 | 5.0 | 25 | 0.4 | 0.42 / 0.45 | 0.98 / 1.05 |
| 5b | 35 | 5.5 | 25 | 0.4 | 0.80 / 0.79 | 0.58 / 0.62 |
| 5b | 35 | 6.0 | 25 | 0.4 | 1.18 / 1.14 | 0.39 / 0.44 |
| 5b | 35 | 6.5 | 25 | 0.4 | 1.57 / 1.50 | 0.30 / 0.34 |
| 6b | 35 | 5.5 | 20 | 0.4 | 0.77 / 0.71 | 0.56 / 0.62 |
| 6b | 35 | 5.5 | 25 | 0.4 | 0.85 / 0.79 | 0.57 / 0.62 |
| 6b | 35 | 5.5 | 35 | 0.4 | 0.99 / 0.93 | 0.61 / 0.64 |
| 6b | 35 | 5.5 | 40 | 0.4 | 1.03 / 0.99 | 0.65 / 0.65 |

| Variant | Permeate flow: mean error / bias | Salt passage: mean error / bias |
|---|---|---|
| **Full model** | **6.5 % / +1.4 %** | **8.8 % / +6.5 %** |
| No concentration polarization (Sekino's "NC") | 89 % / +89 % | 52 % / -52 % |
| No bore pressure drop (Sekino's "NF") | 10 % / +9.9 % | 5.2 % / -1.0 % |

This confirms Sekino's conclusion that polarization and the bore pressure drop are both needed for flux. Without
polarization the model is badly wrong. Without the bore pressure drop it overpredicts flux by about 10 %, although
its salt passage happens to be slightly closer. The worst full-model point is 10 % recovery (+17 % flux), where the
feed flow and therefore the Reynolds number are highest.

Assumptions specific to this case:
- Pressures in the figures are taken as gauge, with the permeate at atmospheric pressure.
- A and B are scaled with mu(25 degC)/mu(T) for the temperature series (Fig. 6b). Sekino does not state his
  temperature correction.
- The Reynolds number uses the interstitial velocity, and the Ergun particle size is the fiber outer diameter.

Correction to an earlier source: Moreira (2022) lists B = 8.12e-9 m/s for this module. Sekino's Table 3 gives
8.12e-10. The library uses the original value.

Verification (axial mode, `verify_ro.py`): the analytic limit is reproduced within 0.2 % (20.67 vs 20.72 m^3/d),
and water and salt balances close to 1e-15.

## 6. Regression

The v0.1 examples (`DMHP_Nominal`, `SMHP_Nominal`) give the same results as v0.1 to all printed digits
(m_removed 0.7575 g/s, W_DMHP 1548.4 W). Sections 2 (air separation) and 5 (RO) are unchanged to all digits in v0.3.

## 7. v0.3 stress tests: feed side, end zones, thin disks, maldistribution (`stress_tests.py`)

Models: `Examples.Verification`. The long reference modules are the CO2/CH4 module of `CO2CH4RealGas`, the Hylle
DCMD module with 3.5 % brine, and the Sekino HR8355 geometry in axial flow (2 m^3/h, 55 bar).

**A. Every combination converges and conserves mass and energy.** 8 gas cases (feed in lumen or shell ×
counter/co-current × end zones on/off, Peng-Robinson), 8 DCMD cases and 8 RO cases (feed side × permeate direction
× end zones). Worst errors over all 24: mass 1.1e-14, energy 5.7e-9 (gas, relative to R T × feed). Counter-current
residuals at most 1e-8.

| Module (long) | Feed in lumen | Feed on shell | End zones on (lumen / shell feed) |
|---|---|---|---|
| Gas, counter-current, stage cut | 0.3721 | 0.3713 | +0.01 % / +0.04 % |
| DCMD, counter-current, distillate g/s | 0.0866 | 0.0991 | +0.1 % / +0.3 % |
| RO, permeate m^3/d | 5.35 | 11.64 | -0.0 % / +3.0 % |

End zones matter little in these long, slim modules: together they cover d_sh/L = 4-19 % of the length, and the
axial core dominates. The largest effect is RO with shell feed, where they cover 19 % of the 0.99 m length (d_sh 0.19 m)
and the shell-side film controls polarization.
RO with lumen feed makes less than half the permeate because the 70 um bores lose 14 bar of feed pressure.

**C. Thin disks and dinner plates.** Same membrane area as the long module but 2 cm long (disk: d_sh 13.4 cm gas,
10.6 cm DCMD; RO disk 5 cm long, 0.85 m wide), and 0.5 m plates with the flows scaled to the area:

| Case | Cross flow (2-D) | Same disk solved 1-D | Long module |
|---|---|---|---|
| Gas, shell feed, PR: stage cut | 0.3690 | 0.3672 | 0.3713 (counter), 0.3605 (co) |
| DCMD, lumen feed: distillate g/s | 0.0868 | 0.0587 (-32 %) | 0.0866 |
| DCMD, shell feed: distillate g/s | 0.0956 | 0.0510 (-47 %) | 0.0991 |
| DCMD 0.5 m plate, shell feed: g/s | 2.26 | | |
| RO disk, shell feed: m^3/d | 13.5 | | 11.6 |

All converge (cross flow is a single sweep, no iteration). Cross flow lands between co- and counter-current, as it
must. Solving a disk 1-D is badly wrong for liquids, because the 1-D shell velocity is nearly zero; that case now
warns. The RO disk makes more permeate than the long module because its 5 cm bores have almost no pressure build-up.

**D. Grid convergence.** DCMD long module: n = 10 to 160 changes the distillate by 0.003 %. DCMD disk: 20 × 10 cells
are within 0.02 % of 80 × 40. Gas modules (PR): within 0.05 % over n = 10-80.

**E. Shape invariance.** With films and friction switched off, the 1-D model depends on the geometry only through
the membrane area. A long module and a disk of the same area agree within 2e-5 in stage cut (the disk's area is
6e-5 smaller from rounding), for counter-current, co-current and shell feed.

**F. Independent references.**

| Check | Model | Reference | Difference |
|---|---|---|---|
| Gas cross flow, ideal gas, isothermal, no films or friction: stage cut | 0.38626 | 0.38673 (separate 2-D RK2 integration, 160 × 320) | -0.12 % |
| Same, permeate CO2 fraction | 0.74343 | 0.74262 | +0.11 % |
| DCMD heat-exchanger limit (flux off, films very large), counter, NTU 0.29: effectiveness | 0.24506 | 0.24505 (closed form) | +0.004 % |
| Same, co-current | 0.24330 | 0.24329 | +0.003 % |
| Same, counter, NTU 2.9 | 0.90542 | 0.90552 | -0.011 % |
| Same, disk in cross flow (both unmixed), NTU 0.29 | 0.24422 | 0.24425 (exact series) | -0.011 % |
| Same, cross flow, NTU 2.9 | 0.86822 | 0.86927 | -0.12 % |

**G. Calculated maldistribution (5 parallel shell channels vs a uniform shell).**

| | No spread (σ → 0) | 1 fiber/cell | 10 fibers/cell | 100 fibers/cell | Auto (molecular mixing) |
|---|---|---|---|---|---|
| Gas, shell feed (stage cut) | -0.1 % | -35.5 % | -4.0 % | -0.5 % | -0.8 % |
| DCMD, lumen feed (flux) | -0.0 % | -36.6 % | -2.3 % | -0.2 % | -36.6 % |
| DCMD, shell feed (flux) | +0.0 % | -21.5 % | -2.4 % | -0.3 % | -21.5 % |
| RO, shell feed (permeate) | -0.0 % | -47.8 % | -6.8 % | -0.7 % | -23.1 % |

With no packing spread, the channel model reproduces the uniform module (the small gas difference is the wall
annulus). The result depends strongly on the cell size, which encodes lateral mixing; see `V03_SHELL_SIDE.md`,
section 4. The DCMD rows use the 19-fiber Hylle module, which is too small for packing statistics (the model warns);
they test the mechanics only.

---

## How to re-run

```
pip install CoolProp scipy numpy
export PATH=<OpenModelica bin>:$PATH          # omc must be on the path
python3 validation/validate_dcmd.py
python3 validation/validate_airsep.py
python3 validation/validate_vmd.py
python3 validation/validate_ro.py
python3 validation/verify_ro.py
python3 validation/check_media.py
python3 validation/stress_tests.py
```

If OpenModelica cannot download the MSL, point `MSL_SCRIPT` at a .mos file that loads it.
