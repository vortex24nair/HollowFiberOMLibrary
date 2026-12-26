# HollowFiber v0.3: feed side, cross-flow end zones, thin disks and shell maldistribution

v0.3 is about the shell side, where real modules deviate most from the textbook "ideal parallel flow" picture.
It adds four things to every module (gas, DCMD, RO):

1. a free choice of which side carries the feed, with the equations switched accordingly;
2. cross-flow end zones at the shell ports;
3. a full 2-D cross-flow solver for thin, disk-shaped modules (the "dinner plate" case);
4. two ways to account for shell-side maldistribution: an empirical factor and a calculated parallel-channel model.

It also adds entrance-length (Graetz) diagnostics, an energy-balance output, and several numerical improvements.
With all the new options at their defaults the validated v0.2 results are unchanged, apart from two fixes
listed at the end.

---

## 1. Which side is the feed?

Every module has `feedInLumen` (true = feed inside the fibers, false = feed on the shell side). What changes:

| | Feed in lumen (`feedInLumen = true`) | Feed on shell (`feedInLumen = false`) |
|---|---|---|
| Feed film coefficient | lumen correlation (Lévêque / Graetz / Gnielinski, `lumenModel`) | shell correlation (`shellModel`), cross-flow correlation in end zones |
| Permeate film coefficient | shell correlation | lumen correlation |
| Feed pressure drop | Darcy-Weisbach on d_i, per fiber | Darcy-Weisbach on the shell hydraulic diameter (axial) or Ergun (cross flow) |
| Membrane area for the flux | gas: outer area (permeance basis); DCMD: log-mean area; RO: active layer faces the feed, so d_i | gas: outer; DCMD: log-mean; RO: d_o |
| DCMD area ratios a_f, a_p | a_f = d_i/d_lm, a_p = d_o/d_lm | a_f = d_o/d_lm, a_p = d_i/d_lm |
| RO permeate pressure build-up | permeate on the shell: Darcy-Weisbach with the shell correlation | permeate in the bores: Hagen-Poiseuille per fiber, 128 μ Q_fiber/(π d_i^4) per unit length |

The RO case is where v0.2 had a gap: with the feed in the lumen it still applied the bore Hagen-Poiseuille
build-up to the permeate, which is on the shell. v0.3 switches the permeate-side pressure law with the side.
The effect is large in a seawater RO module with 70 μm bores: lumen feed loses 14 bar of feed pressure along 1 m
and makes less than half the permeate of shell feed, which is why such modules are shell-fed.

`counterCurrent` (gas, DCMD) and `permeateCoCurrent` (RO) still set the relative flow direction.

---

## 2. Cross-flow end zones

### What they are

The shell fluid enters and leaves through side ports, at right angles to the fibers. Near each port it has to turn:
close to the inlet it flows *across* the fibers before it settles into flowing along them, and the reverse happens
at the outlet. These two regions are the **cross-flow end zones**. In them:

- the velocity that matters for the film coefficient is the velocity *across* the fibers, and transfer across a
  bundle is much better than along it (fibers break up the boundary layer, as in a tube bank);
- the shell stream meets each fiber column once, so the local flow arrangement is cross flow, not counter flow.

The rest of the module (the core) is in axial flow, as before. A common estimate of the zone length is about
half the shell diameter (Oh et al. 2025 use this for their DM and RM modules). For a long, slim module (L ≫ d_sh)
the zones are a small fraction of the length and their effect is small. For a short, fat module they dominate.

### How the library models them

Parameters: `crossFlowEnds` (default false), `endZoneLength` (default 0.5 d_sh, capped at L/2), `crossModel`,
`Sh_cross_user` / `Nu_cross_user`.

For the segments whose midpoint lies within `endZoneLength` of either end:

- **Velocity:** the shell flow passes through the frontal area d_sh × L_end, so u_c = V̇_shell/(d_sh L_end).
  The Reynolds number uses the fiber outer diameter, Re_c = ρ u_c d_o / μ.
- **Correlation** (`crossModel`):
  - `YangCussler` (default): Sh = 1.38 Re_c^0.34 Sc^0.33 (Yang & Cussler 1986, flow across hollow fibers);
  - `Zukauskas`: Nu = C Re^m Pr^0.36, in-line tube banks, C/m = 0.9/0.4 (Re < 100), 0.52/0.5 (< 1000), 0.27/0.63 (above);
  - `Sekino`: Sh = 0.048 Re_i^0.6 Sc^1/3 with the interstitial velocity, Re_i = Re_c/(1 − Φ) (radial-flow RO bundle);
  - `SameAsAxial`: keep the axial shell correlation (the zones then only affect the reported fraction);
  - `UserConstant`.
  The Sherwood or Nusselt number is based on d_o: k = Sh D/d_o, h = Nu λ/d_o. The same Chilton-Colburn analogy
  (Sc for mass, Pr for heat) is used as everywhere else.
- **Heat exchange arrangement (gas module):** the segment heat transfer uses the cross-flow ε-NTU relation with
  the shell stream mixed (Oh et al. 2025, Eq. 55) instead of the counter/co-current one.
- **Output:** `crossFlowFraction` = 2 L_end / L.

---

## 3. Thin disks: full cross flow on a 2-D grid

When `crossFlowEnds = true` and the two zones meet (2 L_end ≥ L, so L ≤ d_sh with the default zone length), there
is no axial core left. The module is then a **cross-flow device**: the shell fluid crosses the bundle from one port
to the other while the lumen fluid flows along the fibers. A 1-D axial model is the wrong model here. It sends the
shell fluid along a 2 cm path through a bed 50 cm wide, so its velocity, and its film coefficient, are near zero.
In the DCMD disk test that underpredicts the distillate by a third. The library warns
(`L <= d_sh ... set crossFlowEnds = true`) whenever a disk-like module is solved 1-D.

The final parameter `fullCrossFlow` switches the module to a 2-D solver:

- The bundle is mapped onto an equal-area rectangle: path length X = π d_sh/4 across, width d_sh, height L.
  The grid has `nCross` columns across (x, shell flow direction) and `n` rows along the fibers (z, lumen direction).
- Each column holds n_f/nCross fibers and carries 1/nCross of the lumen flow; each row carries 1/n of the shell flow.
- Cell (i, j) needs the shell row j after column i − 1 and the lumen column i after row j − 1. Both streams are
  one-directional, so the grid is solved in **a single sweep, with no iteration**. This is why the disk case is
  fast and robust (one pass even with Peng-Robinson).
- Shell transfer: the cross-flow correlation with the frontal velocity of the row (u_c = V̇_row/(d_sh Δz)).
  Shell pressure drop: Ergun across the bed, with the fiber diameter as particle size and porosity 1 − Φ:
  dp/dx = 150 (1−ε)²/ε³ μ u_c/d_o² + 1.75 (1−ε)/ε³ ρ u_c²/d_o.
- Cell transfer: the same local functions as the 1-D modules (gas: `feedSegment` with the cross-flow ε-NTU for
  heat and adaptive sub-steps; DCMD: second-order element update; RO: see below).
- The outlets of all rows and all columns are mixed: mass and species add; temperature from the mixed enthalpy;
  pressure flow-weighted.
- **RO in cross flow (shell feed):** every row sees the same feed history, so the feed state varies only across
  the bundle and the pressure outside each fiber is uniform along it. The bore build-up then has the analytic
  Hermans/Orofino solution, η = tanh(aL)/(aL)/(1 + K R_s), the same one Sekino uses for his radial-flow module, and
  the solver marches the feed across the bundle with A_eff = η A. With the feed in the lumen, cross flow only
  affects the shell permeate, whose pressure is nearly uniform, so the normal axial solver is used.
- The parallel-channel maldistribution model (section 4b) describes axial flow and is ignored in full cross flow
  (with a warning).

Accuracy (see `docs/VALIDATION.md`, section 7):
- DCMD in the heat-exchanger limit reproduces the exact both-unmixed cross-flow ε within 0.01 % (NTU 0.3) and
  0.12 % (NTU 3).
- The gas cross-flow solver agrees with an independently coded 2-D integration within 0.12 % in stage cut.
- Grid: 20 × 10 cells are within 0.02 % of the finest grid.

---

## 4. Shell-side maldistribution

Fibers are never perfectly evenly spaced. Where they are loosely packed the shell fluid finds an easy path and
flows faster; where they are tight it hardly moves. Fluid that bypasses through the open regions is under-used, and
the tight regions are starved and saturate early. Both effects lower the module's performance compared with the
uniform-shell model. A second bypass forms at the shell wall: fiber centers cannot come closer to the wall than
d_o/2, so there is a ring of low packing around the bundle, wider if there is a clearance gap.

### 4a. Empirical factors (quick)

- `shellTransferFactor`: a multiplier on every shell-side Sh and Nu (default 1).
- `effectiveAreaFraction`: the fraction of the membrane area that is active (default 1).

Both have to be calibrated against data for the module in question.

### 4b. Calculated: parallel shell channels

Set `nChannels` > 1. The shell is split into parallel channels that do not exchange fluid along the module:

- **Channel 1, the wall annulus:** thickness t_w = `wallGap` + d_o/2. The outer d_o/2 layer holds fibers at half
  the bulk density (their centers cannot be closer to the wall); the gap holds none. The bulk density follows
  from conserving the total fiber count.
- **Channels 2..nChannels, the bulk:** equal cross-sections. Their packing fractions are the quantiles
  (k − 0.5)/n_b of a normal distribution with mean Φ_bulk and relative spread σ_Φ. The quantiles are renormalized
  so the fiber count is exact.
- **The spread** comes from the statistics of randomly placed hard disks. For a cell that holds N fibers on
  average, the relative variance of the local packing is S(0)/N, with the 2-D hard-disk structure factor from
  scaled-particle theory, S(0) = (1 − Φ)³/(1 + Φ). So σ_Φ = √(S(0)/N). `sigmaPhi_user` overrides it.
- **Flow split:** all channels share the same inlet and outlet header, so they have the same pressure gradient.
  The shell flow divides so that each channel's Darcy-Weisbach gradient (on its own hydraulic diameter, with the
  selected friction law, laminar or turbulent) is equal. The solver bisects on the common gradient. Bulk channels
  use d_h = d_o (1 − Φ_k)/Φ_k.
- **Lumen flow** divides in proportion to the fiber count (the fibers share a header).
- Each channel is solved as its own module, with its own fiber count, flow area, hydraulic diameter and packing
  fraction. The outlets are mixed by mass, species and enthalpy.
- Outputs: `shellFlowFraction[k]`, `channelPhi[k]`, `sigmaPhi`.

**The cell size N (`fibersPerCell`) is the physics that matters.** It says over how many fibers the fluid mixes
sideways during its passage, and the result depends strongly on it:

| 5 channels vs uniform | 1 fiber/cell | 10 fibers/cell | 100 fibers/cell | auto (molecular mixing) |
|---|---|---|---|---|
| Gas, shell feed (stage cut) | −36 % | −4 % | −0.5 % | −0.8 % |
| DCMD, lumen feed (flux) | −37 % | −2 % | −0.2 % | −37 % |
| RO, shell feed (permeate) | −48 % | −7 % | −0.7 % | −23 % |

- `fibersPerCell = 1` (default): one Voronoi cell per fiber and no lateral mixing. This is the published
  random-packing approach (Chen & Hlavacek 1994; Zheng et al. 2003). It is an upper bound on the loss.
- `fibersPerCell <= 0`: calculated from molecular lateral mixing. A fluid element spreads sideways by
  ℓ = √(D_T L/u) during its passage through the module, so fluctuations smaller than about 2ℓ average out:
  N = Φ (2ℓ)²/d_o². D_T is the slowest species diffusivity for gas, the larger of the thermal and salt diffusivity
  for DCMD, and the salt diffusivity for RO; u is the mean shell velocity at the inlet. This is this library's own
  estimate, not a published model. Gases diffuse fast enough to nearly average out maldistribution; liquids do
  not. Real fibers are not perfectly straight, which adds mechanical mixing, so for liquids the truth is likely
  between "auto" and 100 fibers/cell.
- The model needs many fibers: it warns when n_f < 50 × nChannels (the 19-fiber Hylle module, for example, is too
  small for packing statistics).

Without a measured residence-time distribution or a CFD study of the actual bundle, treat the channel model as a
bound, and use 4a to calibrate.

### 4c. Still not modeled

- Flow around the circumference (perpendicular to the fibers and to the port axis), the effect you mentioned.
  The channel model does not let fluid move between channels.
- The entrance distribution from a single side port into the bundle (the 2-D cross-flow solver assumes the shell
  flow is spread evenly over the frontal area).

---

## 5. Entrance length (Graetz) diagnostics

The output `lumenEntrance` (record `Correlations.EntranceInfo`) gives, for the stream inside the fibers:

- Re, Gz_mass = Re Sc d_i/L, Gz_heat = Re Pr d_i/L;
- the developing fraction of the fiber length for velocity (0.05 Re d_i/L), concentration (0.05 Re Sc d_i/L) and
  temperature (0.05 Re Pr d_i/L), each capped at 1.

With `lumenModel = Auto` the lumen Sh and Nu already include the developing region: the VDI combined correlation
blends Lévêque (developing) and 3.66 (developed). The diagnostics catch the manual choices that contradict the regime:

- `FullyDeveloped` while more than 30 % of the fiber is still developing: transfer is underpredicted. Warning.
- `Leveque` while less than 10 % is developing: the developing-flow law is used where the profile is developed. Warning.

Examples: in the DMHP module the concentration profile develops within about 1 % of the fiber; in the Hylle DCMD
module the thermal profile develops over the whole fiber, which is why `Auto` matters there.

---

## 6. Other changes

- `energyBalanceError` output on the gas and DCMD modules (|H_in − H_out| relative to the transferred heat; warns above 1e-4).
  `massBalanceError` on every module.
- **DCMD energy balance is now exact.** The enthalpy that moves from the feed to the permeate is the heat flux
  (latent + conduction) plus the sensible enthalpy of the vapour, h_l(T_fm). v0.2 left out that sensible part, about
  2 % of the heat. Both streams are marched in enthalpy, and temperatures come from the integral of cp.
- **DCMD element update is second order** (Heun predictor-corrector) with sub-steps from the element NTU, plus an
  ε-NTU cap when an element is thermally unresolved. 20 segments now give 6 significant digits.
- DCMD permeate outlet pressure in counter-current was reported as the inlet pressure; it now includes the
  permeate-side pressure drop.
- **Gas counter-current solver:** the Newton/Broyden iteration now refreshes its finite-difference Jacobian when
  Broyden stalls, and takes a damped fixed-point step if even that fails; maxIter 80. This fixed a v0.2 case that
  never converged (section 7 of VALIDATION.md).
- Liquid property calls are clamped to the fit range (1-99 °C) during iterations.

## 7. New parameters (all modules unless noted)

| Parameter | Default | Meaning |
|---|---|---|
| `crossFlowEnds` | false | Cross-flow zones at the shell ports; when they meet, full 2-D cross flow |
| `endZoneLength` | 0.5 d_sh | Length of each zone (capped at L/2) |
| `crossModel` | YangCussler | YangCussler, Zukauskas, Sekino, SameAsAxial, UserConstant |
| `Sh_cross_user` (gas), `Nu_cross_user` (liquid) | 5 | Used with UserConstant |
| `nCross` | 10 | Cells across the bundle in full cross flow |
| `shellTransferFactor` | 1 | Empirical multiplier on shell Sh and Nu |
| `effectiveAreaFraction` | 1 | Empirical active-area fraction |
| `nChannels` | 1 | Parallel shell channels (1 = uniform shell) |
| `wallGap` | 0 | Clearance between bundle and shell wall |
| `fibersPerCell` | 1 | Mixing cell size; ≤ 0 = from molecular lateral mixing |
| `sigmaPhi_user` | 0 | Override of the relative packing spread |

New outputs: `crossFlowFraction`, `fullCrossFlow`, `shellFlowFraction[]`, `channelPhi[]`, `sigmaPhi`,
`lumenEntrance`, `energyBalanceError`, `massBalanceError`.

## References

- Yang, M.-C., Cussler, E. L. (1986). Designing hollow-fiber contactors. *AIChE J.* 32, 1910-1916.
- Žukauskas, A. (1972). Heat transfer from tubes in crossflow. *Adv. Heat Transfer* 8, 93-160.
- Chen, V., Hlavacek, M. (1994). Application of Voronoi tessellation for modeling randomly packed hollow-fiber bundles. *AIChE J.* 40, 606-612.
- Zheng, J.-M., et al. (2003). Effect of random packing on shell-side flow and mass transfer in hollow fiber module described by normal distribution function. *J. Membr. Sci.* 216, 81-93.
- Bao, L., Lipscomb, G. G. (2002). Mass transfer in axial flows through randomly packed fiber bundles (two papers). *J. Membr. Sci.*; they find random packing lowers shell-side mass transfer substantially.
- Sekino, M. (1995). Study of an analytical model for hollow fiber reverse osmosis module systems. *Desalination* 100, 85-97.
- Oh et al. (2025), the DMHP paper of v0.1 (end-zone length and cross-flow ε-NTU, Eq. 55).
- Ergun, S. (1952). Fluid flow through packed columns. *Chem. Eng. Prog.* 48, 89-94.
