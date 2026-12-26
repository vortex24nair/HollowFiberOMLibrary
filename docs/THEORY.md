# HollowFiber: theory, equation map, assumptions and a worked example

Every model in this library comes from one paper:

> J. Oh, A.J. Fix, M.A. Rahman, D. Ziviani, J.E. Braun, D.M. Warsinger,
> *Dual-Module humidity pump with hollow fiber membranes for isothermal dehumidification in industrial drying*,
> Applied Thermal Engineering 261 (2025) 125062. https://doi.org/10.1016/j.applthermaleng.2024.125062

Page numbers below are the journal page numbers printed at the foot of each page (1 to 25).

---

## 1. What the library models

The dual-module humidity pump (DMHP, paper Fig. 3b, p. 5) removes water vapour from warm drying air without
condensing it:

```
 state 1        state 2              state 3'
 dryer inlet -> [Dryer] -> [ DM  lumen ] -> dry air back to the heat pump
                              | shell (vacuum)
                              v state 4
                            [WVC] state 5 -> [ RM lumen ] -> state 6 -> [VP] -> ambient
                                                 | shell
 ambient (8) -> [HRV] (9) -> [AH] (10) -> [ RM shell ] -> (11) exhaust
```

| Library class | Paper | What it does |
|---|---|---|
| `Components.ProcessAirSource` | Table 2 (p. 7) | Dryer inlet air from T, dew point and volume flow |
| `Components.Dryer` | Sec. 3.1, Eqs. (1)-(4), p. 6 | Isenthalpic drying with a drying effectiveness |
| `Components.DehumidificationModule` | Secs. 3.3.1-3.3.4, Eqs. (20)-(65), pp. 8-11 | Lumped DM with a log-mean partial-pressure driving force |
| `Components.WaterVaporCompressor` | Sec. 3.4, Eqs. (67)-(69), (75)-(76), p. 12 | Raises the vapour pressure so it can be rejected |
| `Components.RejectionModule` | Sec. 3.3.5, Eqs. (34)-(59), (66), pp. 11-12, Fig. 5 | Discretized RM, solved with the paper's shooting method |
| `Components.VacuumPump` | Sec. 3.4, Eqs. (67)-(75), p. 12 | Two-stage screw VP with under/over-compression losses |
| `Components.AuxiliaryHeaterHRV` | Sec. 3.5, Eqs. (77)-(80), pp. 12-13 | HRV pre-heat plus on/off heater that stops membrane wetting |
| fan power inside DM, RM, HRV | Eq. (80), p. 13 | Fan power from volume flow and pressure drop |
| `Examples.DMHP_Nominal` | Fig. 3b + Table 2 | Whole DMHP at the paper's nominal point |
| `Examples.SMHP_Nominal` | Fig. 3a | Single-module pump, for comparison |

**Not modelled:** the two-stage flash-tank heat pump (Sec. 3.2, Eqs. 5-19, pp. 6-8). It needs R1234ze(E)
refrigerant properties that the Modelica Standard Library does not contain. The library therefore reports the
DMHP's own power. `Examples.DMHP_Nominal` has a parameter `W_HP` where you can enter the heat pump power from
your own model to get the paper's full SMER, Eq. (83).

---

## 2. The equations, step by step, in the order the system is solved

The calculation order follows the paper's flow chart (Fig. 6, p. 13): dryer, then DM, then WVC, then the heater,
then RM, then VP.

### Step 1: dryer inlet air (Table 2, p. 7)
The vapour partial pressure is the saturation pressure at the dew point, `p_v1 = psat(T_dp)`. The humidity
ratio follows from Eq. (3), `w1 = 0.622 p_v1/(p - p_v1)`. The dry-air mass flow is the volume flow times the
dry-air density, `m_a = V p_a/(R_a T)`.

### Step 2: dryer (Sec. 3.1, p. 6)
- **Eq. (1)** drying effectiveness: `eps_dry = (p_v2 - p_v1)/(p_v,sat - p_v1)`
- **Eq. (2)** pressure: `p_tot,2 = p_tot,1 - dp_dry = p_v2 + p_a2`
- **Eq. (3)** humidity ratio: `w2 = 0.622 p_v2/p_a2`
- **Eq. (4)** outlet temperature from the humid-air equation of state at `h2 = h1` (isenthalpic, evaporative cooling)

> **Interpretation (my choice, switchable).** The paper describes `p_v,sat` as the saturation pressure at the
> dryer outlet temperature. Read literally, that gives about 2x the water removal the paper reports (1.78 vs
> about 0.8 g/s). The physical maximum the outlet can reach is the saturation state on the same enthalpy line,
> i.e. the adiabatic-saturation (wet-bulb) point. With that reading the removal is 0.25 / 0.76 / 1.27 g/s at
> eps_dry = 0.1 / 0.3 / 0.5, against the paper's 0.27 / ~0.81 / 1.35. Removal is then exactly linear in eps_dry,
> as in the paper's Fig. 7c. That reading is the default (`useAdiabaticSaturation = true`). Set it to `false` for
> the literal reading.

### Step 3: dehumidification module (DM)

**3a. Geometry, Sec. 3.3.1, p. 8.** The feed air flows inside the fibers (lumen). Vacuum is applied to the shell.
- **Eq. (20)** number of fibers: `n_f = Phi d_sh^2/d_o^2`
- **Eqs. (21)-(22)** flow areas: `A_c,sh = (1-Phi) pi d_sh^2/4`, `A_c,lu = n_f pi d_i^2/4`
- **Eqs. (23)-(25)** hydraulic diameters (Happel free surface): `d_c = d_o Phi^-1/2`, `d_h,sh = d_c - d_o`, `d_h,lu = d_i`
- **Eqs. (26)-(27)** form factors: `L_f = r_Ld d_sh`, `t_p = r_td d_o`
- **Eq. (28)** membrane area: `A_o = n_f pi d_o L_f`
- Below Eq. (42): `d_m = d_o - 2 t_p = d_i + 2 t_d`. The dense layer is on the inside and the porous support on the outside.

**3b. Membrane properties, Sec. 3.3.2, pp. 8-10.**
- **Eq. (29)** porous-layer permeability: `P_p,v = [R T (y_a/D_K,v + 1/D_M,v)]^-1`
- **Eq. (30)** Knudsen diffusion: `D_K,v = (eps_p/tau_p)(d_p/3) sqrt(8 R_v T/pi)`
- **Eq. (31)** molecular diffusion: `D_M,v = (eps_p/tau_p) D_va`
- **Eq. (32)** dense layer, solution-diffusion: `P_d,v` (input, in Barrer)
- **Eq. (33)** dense-layer air permeability: `P_d,a = P_d,v/alpha`

> **Units note (my correction).** Eq. (42) divides the permeability by M_v, so P must be molar,
> mol/(m s Pa). Eq. (29) as printed uses R_v, which would give kg/(m s Pa), and dividing by M_v again would then
> be wrong. The library uses the universal gas constant R in Eq. (29). That is the same physics, with
> consistent units.

**3c. Transfer coefficients, Sec. 3.3.3, p. 10.**
- **Eq. (34)** `Re = G d_h/mu`. **Eq. (36)** `Sc = nu/D_va`.
- **Eq. (38)** lumen Sherwood number (Leveque): `Sh_lu = 1.62 Gz^(1/3)`, with `Gz = (d_h/L) Re Sc`
- **Eq. (40)** `k = Sh D/d_h`
- **Eq. (42)** overall vapour coefficient. The resistances add in series (lumen film, dense layer, porous layer,
  shell film): `1/U_m,v = R_v T_lu/k_lu (d_o/d_i) + ln(d_m/d_i) d_o/(2 P_d,v M_v) + ln(d_o/d_m) d_o/(2 P_p,v M_v) + R_v T_sh/k_sh`
- **Eq. (43)** the same for air, with R_a, M_a, P_d,a and P_p,a.
- In the DM the shell film term is dropped. The paper's reason (Sec. 3.3.4, p. 11) is that there is no bulk flow
  along the membrane on the vacuum side.

**3d. DM solution, Sec. 3.3.4, p. 11.**
- **Eq. (60)** water to remove: `m_v4 = m_a2 (w2 - w3')`, where w3' is the target, equal to the dryer-inlet w1
- **Eq. (61)** lumen pressure drop (Darcy-Weisbach, laminar): `dp = (1/2)(G^2/rho)[f L/d_h + SumK]`, `f = 64/Re`
- **Eq. (62)** lumen-outlet vapour pressure, from the averaged specific humidity capacity:
  `m_v4 = m_a2 [(0.622/p_a2 + 0.622/(p3' - p_v3'))/2] (p_v2 - p_v3')`. This is solved for p_v3'.
- **Eq. (63)** log-mean driving force: `m_v4 = U_m,v A_o (p_v2 - p_v3')/ln[(p_v2 - p_v4)/(p_v3' - p_v4)]`.
  Rearranged explicitly, with `X = U_m,v A_o (p_v2 - p_v3')/m_v4`: `p_v4 = (p_v2 - p_v3' e^X)/(1 - e^X)`.
- **Eq. (64)** air leak and vacuum composition: `w4 = m_v4/m_a4 = 0.622 p_v4/p_a4`, with `m_a4 = U_m,a A_o dp_a,LM`.
  This is solved for p_a4.
- **Eq. (65)** check value: `w3',real = (m_v2 - m_v4)/(m_a2 - m_a4)`. The paper reports under 0.1% error vs the
  target when the selectivity is above 10^4.
- **Eq. (80)** fan power: `W_fan = V dp/(eta_fan eta_mot)`

### Step 4: water vapour compressor (Sec. 3.4, p. 12)
- **Eq. (76)** pressure ratio, set so the RM always has a positive inlet driving force:
  `r_p,WVC = (p_v,amb + dp_v,in,RM)/p_v,vac`
- **Eqs. (68)-(69)** mixture properties: `R_va = (n_va/m_va) R`, `gamma = y_a gamma_a + y_v gamma_v`
- **Eq. (67)** power: `W = (m_va/eta_is) (gamma/(gamma-1)) R_va T_suc [r_p^((gamma-1)/gamma) - 1]`, with a constant
  eta_is = 0.7. The paper deliberately leaves out volume-ratio losses for the WVC.
- **Eq. (75)** discharge temperature: `T_dis = T_sat(p_v,dis) + 5 K`. This assumes the compressor is cooled;
  adiabatic compression would reach about 168 degC (Eq. 74, reported as a diagnostic).

### Step 5: HRV and auxiliary heater (Sec. 3.5, pp. 12-13)
- **Eq. (77)** the heater switches on only if ambient air is colder than the saturation temperature of the WVC
  discharge. Otherwise the vapour-rich lumen gas could condense and wet the membrane. When on, it heats the air
  to `T10 = T_sat(p_v5)`, and `W_AH = m8 (h10 - h9)`.
- **Eqs. (78)-(79)** HRV pre-heat: `T9 = T8 + eps_HRV (T11 - T8)`, with the paper's simplification `T11 ~ T10`.

### Step 6: rejection module (Sec. 3.3.5, pp. 11-12; Fig. 5)
The lumen carries the vapour-rich gas (about 4.5 kPa total pressure). The shell carries heated ambient air at
about 1 atm, flowing the other way. The two streams have very different capacities (Cv,lumen/Cv,shell is about
0.1), so their properties change a lot along the module. The paper therefore discretizes it:

1. Divide the module into n segments. The paper uses 200; the library default is 20, which agrees within 0.1%.
2. **Guess** the shell **outlet** state, which is at the lumen-inlet end.
3. In each segment, compute Re, Sc, Pr, Sh and Nu (**Eqs. 34-38**; shell **Eq. 37**, Costello:
   `Sh_sh = (0.53 - 0.58 Phi) Re^0.53 Sc^0.33`), then the coefficients (**Eqs. 39-43**), the capacities
   (**Eqs. 44-48**: `C_m,v = m_a 0.622/p_a`, `C_m,a = m_v/(0.622 p_v)`, `C_h = m c_p`), the capacity ratios and NTU
   (**Eqs. 49-54**), and the effectiveness: cross-flow **Eq. (55)** in the two end zones of length 0.5 d_sh,
   counter-flow **Eq. (56)** in the middle.
4. Transfer rates (**Eqs. 57-59**): `Q = eps_h C_h,min dT_in`, `m_v = eps_m,v C_m,v,min dp_v,in`, `m_a = eps_m,a C_m,a,min dp_a,in`.
   Water vapour goes from lumen to shell, air from shell to lumen. Pressure drop on both sides comes from Eq. (61).
5. March to the next segment, all the way to the shell inlet.
6. Compare the back-calculated shell inlet with the real one, correct the guess with Newton's method, and repeat
   until they match.
7. **Eq. (66)** vapour balance ratio: `r_vb = (m_v5 - m_v6)/m_v4`

> Eqs. (44)-(48) are coded as `C_m,v = M_v n_tot/p` and `C_m,a = M_a n_tot/p`. These are algebraically identical
> to the paper's forms for an ideal-gas mixture, but they stay finite when one species is almost absent.

### Step 7: vacuum pump (Sec. 3.4, p. 12)
- Two stages with equal ratios: `r_p,VP = sqrt(p_amb/p_vac)` per stage
- **Eqs. (70)-(72)** fixed built-in volume ratio r_V = 2: `p_ad = r_V^gamma p_suc`, `v_ad = R_va T/(p_suc r_V)`,
  `eta_ad = w_is/(w_ad + v_ad (p_dis - p_ad))`, `eta_is = 0.7 eta_ad`
- **Eq. (67)** power, summed over the two stages

### Step 8: system metric (Sec. 3.6, p. 13)
- **Eq. (83)** `SMER = m_v/(W_HP + W_fan + W_VP + W_WVC + W_AH)` in kg/kWh. The examples report `SMER_DMHP`
  (W_HP = 0) and `SMER` (with your W_HP).

---

## 3. Assumptions

### 3.1 Taken from the paper
1. Steady state. The conveyor-dryer case (Sec. 2.1, p. 4); batch transients are not modelled.
2. Isenthalpic dryer (Eq. 4). Isothermal DM: T3' = T4 = T2.
3. No concentration polarization on the DM vacuum side (Sec. 3.3.4).
4. Eqs. (60) and (62) find p_v3' as if no air permeated. The paper shows the error is below 0.1% for selectivity above 10^4.
5. Laminar friction, f = 64/Re. Hexagonal fiber packing with Happel's free-surface model.
6. Leveque (lumen) and Costello (shell) correlations. Heat transfer from the Chilton-Colburn analogy.
7. Quasi-counter flow in the RM, with cross-flow end zones 0.5 d_sh long.
8. WVC: constant eta_is = 0.7 and no volume-ratio losses. Discharge 5 K superheated (cooled compression).
9. VP: two stages, built-in volume ratio 2, eta_rel = 0.7, discharge to 101.325 kPa.
10. Auxiliary heater on/off by Eq. (77). T11 ~ T10. eps_HRV = 0.8, HRV pressure drop 250 Pa.
11. Ideal-gas mixtures throughout.

### 3.2 My additions, because the paper does not specify them
1. **Fluid properties:** saturation pressure (ASHRAE Hyland-Wexler), D_va (Marrero and Mason,
   `1.87e-10 T^2.072/p_atm`), viscosity and conductivity (mole-fraction-weighted pure-gas fits),
   c_p,a = 1006 and c_p,v = 1860 J/(kg K), gamma_a = 1.40 and gamma_v = 1.33, 0.622 = M_v/M_a exactly.
2. **Eq. (1)** read with the adiabatic-saturation state (switchable). See Step 2.
3. **Eq. (29)** uses the universal R for molar units. See Step 3b.
4. **The porous layer sees the gas on its own side:** the vacuum permeate in the DM, the shell air in the RM.
   Molecular diffusion uses D_va at that side's total pressure. Under vacuum this makes Knudsen diffusion dominate.
5. **Entrance/exit loss coefficient** SumK = 1.5 (0.5 in, 1.0 out). The paper uses K but gives no value. In the
   RM it is spread evenly over the segments.
6. **The RM shell-side air flow is an input** (`AmbientAirSource.m_a`, 0.30 kg/s in the example). In the paper it
   equals the heat pump evaporator air flow from Eq. (17), which is not modelled here. The auxiliary-heater and
   fan powers scale with it.
7. **Heat pump not modelled** (Eqs. 5-19). Supply W_HP yourself for Eq. (83).
8. **Both VP stages have the same suction temperature** (intercooled).
9. **The HRV fan pushes through two HRV passes** (supply and exhaust), each with 250 Pa.
10. **The RM energy balance is sensible only.** The enthalpy carried across by the permeating vapour and air is neglected.
11. **WVC:** the Eq. (76) pressure ratio is applied to the total pressure (composition does not change in the compressor).
12. **Option `limitSh`** (default off): the lumen Sh and Nu are not allowed below 3.66, the fully developed laminar
    value. See Section 5.
13. **The paper's Table 2 "overall permeance" (2,560 GPU) is not reproduced.** The paper's own layer model,
    Eqs. (29)-(43), gives about 14,000 GPU at the DM operating point (lumen film 70%, dense layer 26%, porous 3%).
    The paper doesn't say how its 2,560 GPU figure was defined. The library keeps the layer model, because that is
    what reproduces the paper's Section 4 results (Section 4 below). Fixing the permeance at 2,560 GPU would push
    the vapour balance ratio to 0.998, versus the paper's 0.958.

---

## 4. Validation against the paper

The numbers come from `validation/reference_model.py`, a line-by-line Python copy of the Modelica equations.
OpenModelica should reproduce them; run `HollowFiber/Resources/Scripts/runExamples.mos` to confirm.

| Case | Quantity | This library | Paper (where reported) |
|---|---|---|---|
| Nominal | WVC pressure ratio | 2.46 | 2.46 (Sec. 4.1, p. 15) |
| Nominal | VP pressure ratio per stage | 4.79 | 4.80 (Sec. 4.1, p. 14) |
| Nominal | Vapour balance ratio | 0.957 | 0.958 (Sec. 4.1, p. 14) |
| Nominal | VP power, DMHP vs SMHP | -91.1% | -91.4% (Sec. 4.1, p. 14) |
| Nominal | DM Reynolds number | 193 | ~190 (Sec. 4.2.2, p. 16) |
| Nominal | DM area | 214.5 m^2 | 214 m^2 (26.8 m^2 x 8, Sec. 4.2.2) |
| phi_amb = 0.1 | r_vb / WVC r_p / VP r_p | 0.991 / 1.91 / 5.47 | 0.991 / 1.91 / 5.48 (p. 15) |
| T_amb = 40 degC | r_vb / WVC r_p / VP r_p / heater | 0.876 / 3.95 / 3.75 / off | 0.878 / 3.95 / 3.77 / off (p. 15) |
| T_dp 10 to 20 degC | WVC r_p | 3.42 to 1.80 | 3.44 to 1.80 (p. 15) |
| T_dp = 10 / 20 degC | water removal | 0.80 / 0.71 g/s | 0.84 / 0.77 g/s (p. 14) |
| eps_dry = 0.1 / 0.5 | water removal | 0.25 / 1.27 g/s | 0.27 / 1.35 g/s (p. 15) |

The water removal runs about 5-8% below the paper's. Everything downstream of the DM matches closely.

---

## 5. Worked example: `Examples.DMHP_Nominal`

These are the inputs from Table 2 (p. 7). Dryer: 60 degC, dew point 15 degC, 11.3 m^3/min, eps_dry = 0.3,
dp = 0.2 kPa. DM: d_sh = 0.4 m, r_Ld = 2, Phi = 0.8. RM: d_sh = 0.4 m, r_Ld = 3, Phi = 0.2. Fibers: d_o = 1.5 mm,
t_d = 1.5 um, r_td = 0.1. P_d,v = 10^5 Barrer, alpha = 10^5. Ambient: 20 degC, 50% RH. dp_v,in,RM = 3 kPa. Plus my
choice: RM shell air 0.30 kg/s.

**Step 1: inlet air.** p_v1 = psat(15 degC) = **1,705 Pa**, so w1 = 0.622 x 1705/(101325 - 1705) = **10.65 g/kg**.
Dry-air flow m_a = 0.1883 m^3/s x 99,620 Pa/(287.1 x 333.15) = **0.1962 kg/s**.

**Step 2: dryer.** h1 = 1.006(60) + 0.01065(2501 + 1.86 x 60) = **88.18 kJ/kg**. On that enthalpy line the air
saturates at **27.6 degC**, so p_v,sat = **3,705 Pa**. Eq. (1): p_v2 = 1705 + 0.3(3705 - 1705) = **2,305 Pa**.
Eq. (3): w2 = **14.51 g/kg**. Eq. (4): T2 = **50.2 degC**. The product released
0.1962 x (14.51 - 10.65) = **0.757 g/s** of water.

**Step 3: DM.**
- Geometry: n_f = 0.8 x 0.4^2/0.0015^2 = **56,889 fibers**. t_p = 0.15 mm, d_m = 1.200 mm, d_i = 1.197 mm,
  L_f = 0.8 m, A_c,lu = 0.0640 m^2, A_o = **214.5 m^2**.
- Hydraulics: G = 0.199/0.0640 = 3.11 kg/(m^2 s), Re = **193** (laminar), dp = **1,001 Pa** (Eq. 61), p3' = 100,124 Pa.
- Eq. (60): m_v4 = 0.1962(0.014509 - 0.010648) = **0.757 g/s**. Eq. (62): p_v3' = **1,693 Pa**.
- Lumen film: D_va = 2.97e-5 m^2/s, Sc = 0.60, Gz = 0.174, Sh = 0.90 (Eq. 38), k_lu = **0.0224 m/s**.
- Porous layer (vacuum side, 1.84 kPa): D_K = 6.85e-6 m^2/s, much smaller than D_M = 2.7e-4 m^2/s, so it is
  Knudsen-controlled. P_p,v = 2.37e-8 mol/(m s Pa).
- Eq. (42): 1/U_m,v = 8.34e6 (lumen film) + 3.11e6 (dense) + 0.39e6 (porous) = 1.18e7 m/s. U_m,v =
  **8.44e-8 kg/(m^2 s Pa)**, which is about 14,000 GPU. The lumen boundary layer is 70% of the resistance.
- Eq. (63): X = 8.44e-8 x 214.5 x (2305 - 1693)/0.757e-3 = **14.6**. This is also the NTU. The vacuum vapour
  pressure is p_v4 = **1,693 Pa**, i.e. the module pinches: p_v4 is within 0.01 Pa of p_v3'.
- Eq. (64): with selectivity 10^5 and an air partial-pressure difference of about 98 kPa (vs 0.6 kPa for vapour),
  m_a4 = **0.109 g/s** of air still leaks in. p_a4 = 152 Pa, so the vacuum is p4 = **1,845 Pa**.
- Eq. (65): w3',real = 10.654 vs the 10.648 g/kg target (0.06% off).
- Eq. (80): DM fan **273 W**.

**Step 4: WVC.** p_v,amb = 0.5 x psat(20 degC) = 1,169 Pa. Eq. (76): r_p = (1169 + 3000)/1693 = **2.46**.
Mixture: R_va = 440 J/(kg K), gamma = 1.336. Eq. (67): W_WVC = **178 W**. Discharge: p_v5 = 4,169 Pa, T_sat = 29.7 degC,
T5 = 34.7 degC (Eq. 75), p5 = 4,543 Pa.

**Step 5: heater.** Ambient 20 degC is colder than 29.7 degC, so the heater is **on** (Eq. 77). T10 = 29.7 degC.
HRV: T9 = 20 + 0.8(29.7 - 20) = 27.7 degC. W_AH = 0.30 x (h10 - h9) = **592 W**. HRV fan **186 W**.

**Step 6: RM.** n_f = 14,222, L_f = 1.2 m, A_o = **80.4 m^2**, d_h,sh = 1.85 mm. Segments 1-4 and 18-20 use the
cross-flow equation, 5-17 the counter-flow one. In the first segment: Re_lumen = 6.4, Re_shell = 303,
U_m,v = 6.7e-8 kg/(m^2 s Pa), and C_v,lumen = 1.8e-7 vs C_v,shell = 1.9e-6 kg/(s Pa), so CR is about 0.1. Newton
converged in **2 iterations**.

| node | 1 (lumen in) | 5 | 9 | 13 | 17 | 21 (lumen out) |
|---|---|---|---|---|---|---|
| lumen p_v, Pa | 4,169 | 1,502 | 1,141 | 1,142 | 1,145 | 1,148 |
| shell p_v, Pa | 1,541 (shell out) | 1,164 | 1,160 | 1,162 | 1,164 | 1,169 (shell in) |

Almost all the rejection happens in the first 20% of the module. After node 5 the lumen vapour pressure sits
slightly **below** the shell's, so a little vapour flows back in, which is the reverse-flow effect the paper warns
about (p. 17). Result: the lumen leaves with 0.033 g/s of vapour, so **r_vb = 0.957** (Eq. 66). Another 0.040 g/s
of ambient air leaks into the lumen. Lumen outlet p6 = 4,420 Pa. Shell pressure drop 544 Pa, so the RM fan is **209 W**.

**Step 7: VP.** r_p = sqrt(101,325/4,420) = **4.79 per stage**, eta_is = 0.63 (Eqs. 70-72), W_VP = **110 W**.
For comparison, the SMHP pumps the DM permeate directly: 7.41 per stage, **1,227 W**, so the second module
saves 91%.

**Step 8: totals.**

| Item | Power |
|---|---|
| WVC | 178 W |
| Vacuum pump | 110 W |
| Auxiliary heater | 592 W |
| DM fan | 273 W |
| RM shell fan | 209 W |
| HRV fan | 186 W |
| **DMHP total** | **1,548 W** |

SMER_DMHP = 0.757e-3 x 3600/1.548 = **1.76 kg/kWh** (heat pump excluded). The heater is the biggest item, and it
depends on the 0.30 kg/s shell flow I chose. The paper notes that waste heat could replace it (Conclusions, p. 20).

---

## 6. Things to know before you change parameters

- **The Leveque correlation is outside its validity range here.** It is meant for developing flow at high Graetz
  numbers. In the DM, Gz = 0.17; in the RM lumen, Re is below 7. At these conditions Eq. (38) gives Sh = 0.9,
  below the fully developed laminar floor of 3.66, so it underpredicts the lumen film coefficient by about 4x.
  The library follows the paper by default. Set `limitSh = true` to apply the floor. At the nominal point the
  system results barely change, because the DM pinches either way, but the DM NTU goes from 14.7 to 31. Module
  sizing conclusions depend on this choice.
- **DM pinch.** If you make the DM much smaller, X in Eq. (63) falls. Below X of about 1 the module can't reach
  the target humidity, and p_v4 becomes small or negative. Treat that as "module too small".
- **RM start guess.** The shooting method starts from the shell inlet state plus 90% of the lumen vapour. If it
  fails to converge (assert message), raise `maxIter` in `Functions.rmShooting` or change the guess there.
