# HollowFiber v0.2: general modules, physics checks and assumptions

> **v0.3 note:** feed-side choice for every module, cross-flow end zones, the 2-D thin-disk solver, shell
> maldistribution and entrance-length checks are described in `V03_SHELL_SIDE.md`. Where this file and that one
> differ, v0.3 applies (assumptions 1 and 5 below are updated there).

v0.2 adds three general hollow fiber modules next to the v0.1 DMHP components (which are unchanged and still
reproduce Oh et al. 2025; see `THEORY.md`):

| Module | Use it for | File |
|---|---|---|
| `GasModules.GasMembraneModule` | Gas separation (CO2/CH4, O2/N2, ...), vacuum dehumidification, any gas or vapour mixture | `GasModules.mo` |
| `LiquidModules.DCMDModule` | Direct contact membrane distillation (brine or pure water) | `LiquidModules.mo` |
| `LiquidModules.ROModule` | Hollow fiber reverse osmosis (NaCl / seawater) | `LiquidModules.mo` |

All three are **steady-state** (as agreed) and **non-isothermal** where heat transfer matters, and they **check
their own assumptions** while running (Section 3).

---

## 1. Gas module

**Discretization.** The fiber length is split into `n` segments. Co-current flow is solved by a single march from
the feed inlet. Counter-current flow is a boundary-value problem: one *sweep* marches the feed forward against the
current permeate profile, then integrates the permeate backward from its closed (or sweep) end. The permeate profile
is then solved as a fixed point x = G(x): 8 relaxation sweeps, one finite-difference Jacobian, and Broyden updates.
Tolerance: 1e-8 of the feed flow.

**Flux of species i over a segment** (outer-area basis):

  N_i = K_i (f_i,feed - f_i,perm) dA * (1 - e^-NTU)/NTU,  with 1/K_i = 1/Q_i(T) + R T_f/k_f,i (d_o/d_f) + R T_p/k_p,i (d_o/d_p)

- f = fugacity = y phi p from the equation of state (or y p if `useFugacity = false`).
- Q_i(T) = Q_i,ref exp(-E_a,i/R (1/T - 1/T_ref)) (Arrhenius; E_a = 0 by default).
- The film terms are concentration polarization on each side. Each can be switched off (`feedFilm`, `permeateFilm`).
- The factor (1 - e^-NTU)/NTU, with NTU = K dA/C_feed, is the exact depletion of the feed within a segment. It keeps
  the march stable when one segment would otherwise remove more than the feed holds. If a species would still lose
  more than 10 % of its flow in a segment, the segment is split automatically into up to 64 sub-steps.

**Energy.** Both sides carry real-gas enthalpy flows (ideal-gas part plus Peng-Robinson departure). Permeating
species carry their *partial molar* enthalpy from the side they leave, so Joule-Thomson cooling comes out of the
energy balance with no extra model. Wall heat transfer uses epsilon-NTU per segment with
1/U = d_o/(d_i h_lu) + d_o ln(d_o/d_i)/(2 k_wall) + 1/h_sh.

**Pressure drop.** Darcy-Weisbach on both sides, dp/dz = f/d_h rho u^2/2, with the selected friction model.

## 2. Liquid modules

**DCMD.** In every segment the two membrane surface temperatures are solved from
h_f a_f (T_f - T_fm) = J h_fg + (k_m/delta)(T_fm - T_pm) = h_p a_p (T_pm - T_p). This gives temperature
polarization directly. Flux: J = C (a_w(w_fm) p_sat(T_fm) - p_sat(T_pm)), with Knudsen and molecular diffusion
in series, 1/C = 1/C_K + 1/C_M:
- C_K = (2/3)(eps r/(tau delta)) sqrt(8M/(pi R T))
- C_M = (eps/(tau delta)) (pD)/p_a,lm M/(RT), with pD = 1.895e-5 T^2.072 Pa m^2/s

Feed-side salt polarization: w_fm = w_f exp(J/(rho k_f)). Water activity comes from the Pitzer model.
Counter-current flow is solved by Newton shooting on the permeate outlet temperature and flow.

**RO.** Solution-diffusion with film-theory polarization, solved together in each segment:
- Jw = A(dP - pi(c_m) + pi(c_p))
- Js = B(c_m - c_p)
- c_p = B c_m/(Jw + B)
- c_m = c_p + (c_b - c_p) exp(Jw/k)

With shell feed, the permeate pressure builds up inside the bores (Hagen-Poiseuille per fiber, dp/dz = 128 mu Q_fiber/(pi d_i^4); with lumen feed v0.3 uses the shell-side Darcy-Weisbach law instead),
which reduces the local driving force. This is solved by shooting on the closed-end bore pressure (permeate
co-current) or on the total permeate flow (counter-current). Osmotic pressure is pi = -(RT/V_w) ln a_w.

**RO, radial-flow mode** (`radialFlow = true`, Toyobo-type cross-wound bundles, Sekino 1995): the feed flows
radially outward from the core in `n` rings. Each ring holds a share of the membrane area proportional to its
volume. Mass transfer uses Sh = 0.048 Re^0.6 Sc^(1/3) on the fiber outer diameter and the interstitial velocity,
and the shell pressure drop uses the Ergun equation. Along each fiber the bore pressure follows the exact
Hermans/Orofino solution: the mean flux is A_eff (dP - delta pi), with
A_eff = A (tanh(aL)/(aL)) / (1 + K R_s), a^2 = 128 mu d_o A / d_i^4. Here K = pi d_o A tanh(aL)/a, and
R_s = 128 mu L_S/(pi d_i^4) is the tube-sheet resistance. The fiber length L is the wound length, S/(N pi d_o).

---

## 3. Automatic checks of the assumptions

| Assumption | How it is checked | What happens |
|---|---|---|
| Laminar vs turbulent flow | Re on every side, every segment | `Auto` correlations switch: laminar (VDI), blended 2300-1e4, Gnielinski above. Regime reported as `feedRegime`, `permRegime` |
| Correlation inside its range | Re and packing fraction vs the published range | Warning (`shellCorrelationValid`) |
| Ideal gas | Peng-Robinson is always on (default) | It reduces to the ideal-gas law at low pressure, so there is nothing to switch. `Z_feed_min` is reported |
| EOS accuracy | Z < 0.3 (dense, near-critical) | Warning: Peng-Robinson is inaccurate there |
| Single gas phase | Liquid-like PR root has lower Gibbs energy, or water vapour above p_sat | Warning: condensation, gas model invalid |
| Incompressible pressure-drop formula | Mach number | Warning above Ma 0.3 |
| Feed not exhausted | Stage cut | Warning above 0.95 (retentate becomes ill-conditioned) |
| RO film theory | Polarization modulus | Warning above 1.5 |
| Convergence | Shooting / fixed-point residual | Warning with the residual value |

Warnings never stop the simulation. They appear in the simulation log.

---

## 4. Everything you can override

Defaults are the recommended choices; change any of them per module instance.

| Parameter | Default | Options |
|---|---|---|
| `eos` | `PengRobinson` | `IdealGas` |
| `kij` | zeros | Peng-Robinson binary interaction parameters (e.g. CO2-CH4 0.09) |
| `useFugacity` | true | false: partial-pressure driving force |
| `denseViscosity` | true | Jossi-Stiel-Thodos dense-gas correction on/off |
| `feedFilm`, `permeateFilm` | true | Concentration polarization on/off per side |
| `concentrationPolarization` (RO), `feedCP` (DCMD) | true | off |
| `k_user` (RO) | 0 (use correlation) | Fixed mass transfer coefficient |
| `lumenModel` | `Auto` | `Leveque` (Oh et al. Eq. 38), `FullyDeveloped`, `Gnielinski`, `UserConstant` |
| `shellModel` | `Costello` (gas), `Hylle` (DCMD), `PrasadSirkar` (RO) | Any of these, or `UserConstant` |
| `Sh_shell_min` | 0.5 | Floor for stagnant shells |
| `frictionModel`, `f_user` | `Auto` (Churchill) | `Laminar`, `Blasius`, `UserConstant` |
| `tortuosityModel` | `Hylle2` | `MackieMeares`, `InverseSqrt`, `Inverse`, `UserConstant` |
| `conductivityModel` | `Parallel` | `Series`, `UserConstant` |
| `C_factor` (DCMD) | 1 (pure prediction) | Calibration multiplier |
| `boreDrop` (RO) | true | Bore pressure build-up on/off |
| `Q_GPU`, `Ea`, `T_ref` | (input) | Permeance and its temperature dependence |
| `counterCurrent`, `feedInLumen`, `n` | true, true/false, 20-40 | Flow configuration and segments |

---

## 5. Property models and their accuracy (checked, see `validation/check_media.py`)

| Property | Model | Checked against | Accuracy |
|---|---|---|---|
| Gas Z, fugacity | Peng-Robinson, vdW mixing | CoolProp reference EOS, 280-400 K, 1-100 bar | Z within 2.7 %, phi within 3.9 % (CO2, CH4, N2, O2, H2O vapour); one dense near-critical CO2 point (310 K, 100 bar, Z = 0.25) is 10 % off and triggers the warning |
| Enthalpy departure | Peng-Robinson | CoolProp (CO2, 50 bar) | 2 % |
| Ideal-gas cp | cubic fits | CoolProp, 275-600 K | 0.14 % |
| Gas viscosity | Wilke mixing + Jossi-Stiel-Thodos (zero-density offset removed, my modification) | CoolProp up to 100 bar | 5.5 % worst (dilute-only would be up to 18 %) |
| Gas conductivity | Mason-Saxena mixing | CoolProp dilute | 2 % |
| Binary diffusivity | Fuller | literature (H2O-air 2.5e-5 m^2/s at 25 degC) | typical 5-10 % (Fuller) |
| Liquid water rho, mu, k, cp, h_fg | polynomial fits | IAPWS-95 via CoolProp, 0-100 degC | 0.23 % worst |
| Saturation pressure | ASHRAE Hyland-Wexler | IAPWS-95 | 0.02 % |
| NaCl osmotic coefficient | Pitzer (25 degC parameters) | Robinson and Stokes (1959) tables | 0.2 % to 6 mol/kg |
| Brine density, viscosity, cp | linear salinity corrections | seawater values | about 0.5 % (approximation) |

Not used for liquids: Peng-Robinson (liquid water density errors of 5-20 %).

---

## 6. Assumptions of v0.2 (beyond v0.1)

1. Steady state; 1-D plug flow on each side (no radial maldistribution in the shell). *v0.3: optional cross-flow
   end zones, 2-D cross flow for thin modules, and parallel shell channels; see `V03_SHELL_SIDE.md`.*
2. Ideal-gas heat capacity used as the slope when inverting enthalpy (the departure is still in the enthalpy itself).
3. Gas permeance is pressure-independent (no plasticization or competitive sorption); only Arrhenius temperature dependence.
4. Mixture diffusivity from Wilke's rule; diffusivities are not corrected for high pressure.
5. DCMD: pores contain air at `p_pore`. *(v0.2 also neglected the sensible enthalpy carried by the vapour; v0.3 includes it.)*
6. RO: isothermal within the module (A and B can follow mu(25 degC)/mu(T), `tempCorrection`). The permeate osmotic
   pressure uses the local permeate concentration. In radial mode the osmotic term along a fiber is taken at the
   ring-mean flux.
7. Temperatures are kept within 200-800 K, the range of the cp fits.
