# Changelog

## 0.3.0 (2026-12-26)
- Feed on either side in every module (`feedInLumen`). RO with lumen feed now uses the shell-side pressure law for
  the permeate (v0.2 wrongly applied the bore Hagen-Poiseuille build-up).
- Cross-flow end zones at the shell ports (`crossFlowEnds`, `endZoneLength`, `crossModel`: Yang-Cussler,
  Zukauskas, Sekino, same-as-axial, user value), with cross-flow ε-NTU for heat in the gas module.
- Thin, disk-shaped modules: when the end zones meet, the module is solved as a 2-D cross-flow device in one sweep
  (gas, DCMD, RO), with Ergun shell pressure drop. Warning when a disk-like module is solved 1-D.
- Shell maldistribution: `shellTransferFactor` and `effectiveAreaFraction` (empirical), and a calculated
  parallel-channel model (`nChannels`, wall annulus + bulk channels with hard-disk packing statistics,
  equal-pressure-gradient flow split, `fibersPerCell` incl. an automatic lateral-mixing estimate).
- Entrance-length (Graetz) diagnostics (`lumenEntrance`) with warnings when the lumen correlation contradicts the regime.
- `energyBalanceError` and `massBalanceError` outputs.
- DCMD: exact enthalpy balance (includes the vapour's sensible enthalpy, about 2 % of the heat), second-order element
  update, ε-NTU safety cap, permeate outlet pressure fix in counter-current.
- Gas counter-current solver refreshes its Jacobian when Broyden stalls. Fixes the v0.2 Bui VMD point at 0.25 m/s,
  which had not converged (that example now uses 60 segments).
- New examples `ThinDiskDCMD`, `ThinDiskGas`, `ROMaldistribution`; `Examples.Verification` models and
  `validation/stress_tests.py`.
- Validation: DCMD R^2 for the permeate outlet temperature 0.958 -> 0.967, flux error 5.7 -> 5.5 %; VMD point
  corrected; air separation and RO unchanged.
- Usability: icons for every component (a module is drawn as shell, potted headers, fibers and ports), laid-out
  diagrams with routed connections for all examples, and module parameters grouped in dialog tabs (General,
  Physics, Numerics, Shell side). Library icon: a bundle cross-section.
- Python: `examples/python/run_with_ompython.py` (OMPython 4.1 and older) and `parameter_sweep.py` (compile once,
  rerun with -override).
- New README with diagrams, OMEdit screenshots, open-licensed figures from Dibrov et al. (2019) and Cancilla et
  al. (2022), installation and usage instructions, all equations and assumptions.

## 0.2.0 (2026-12-26)
- New general modules: `GasModules.GasMembraneModule` (multicomponent, non-isothermal, counter/co-current,
  Peng-Robinson with fugacity driving force and Joule-Thomson cooling), `LiquidModules.DCMDModule`
  (temperature and concentration polarization), `LiquidModules.ROModule` (solution-diffusion, film-theory CP,
  bore pressure build-up).
- New `Media` (Peng-Robinson / ideal gas, transport properties, IAPWS water fits, Pitzer NaCl) and `Correlations`
  (Churchill friction; laminar/transitional/turbulent Sh and Nu switching; validity checks).
- Run-time warnings for regime, correlation range, condensation, near-critical states, Mach number, stage cut,
  polarization and convergence.
- Validation against Hylle et al. 2023 (DCMD), Fibers 7:43 2019 (air separation), Bui et al. 2022 (vacuum
  dehumidification), Sekino 1995 (RO, radial-flow Toyobo module, 16 points), CoolProp (equation of state).
- RO radial-flow mode with Hermans/Orofino bore hydraulics and Sekino's mass transfer correlation.
- Corrected the HR8355 salt permeability to B = 8.12e-10 m/s (Sekino 1995, Table 3). All results from OpenModelica 1.27.2.
- v0.1 components and examples unchanged (results identical).

## 0.1.0 (2026-12-25)
- First release: DMHP components after Oh et al. (2025).
