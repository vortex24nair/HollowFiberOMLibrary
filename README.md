<p align="center">
  <img src="docs/images/module_anatomy.svg" alt="Labelled cutaway of a hollow fiber module: shell, hollow fibers, tube sheets, headers, lumen and shell ports, cross-flow end zones" width="100%">
</p>

# HollowFiber

**A Modelica library for hollow fiber membrane modules:** gas separation, vacuum dehumidification,
membrane distillation and reverse osmosis, with real-gas thermodynamics, heat transfer, polarization,
cross-flow end zones, thin "disk" modules and shell-side maldistribution. Every model is validated against
published experiments, and every assumption is a parameter you can change.

![version](https://img.shields.io/badge/version-0.3.0-blue)
![OpenModelica](https://img.shields.io/badge/OpenModelica-1.27%20%7C%201.28-2e7d32)
![MSL](https://img.shields.io/badge/Modelica%20Standard%20Library-4.0.0-555)
![license](https://img.shields.io/badge/license-BSD--3--Clause-lightgrey)

| Module | Use it for | Physics |
|---|---|---|
| `GasModules.GasMembraneModule` | CO₂/CH₄, O₂/N₂, H₂O/air, any gas or vapour mixture | Peng-Robinson or ideal gas, fugacity driving force, Joule-Thomson cooling, films, pressure drop |
| `LiquidModules.DCMDModule` | Direct contact membrane distillation of brine | Temperature and salt polarization, Knudsen + molecular diffusion, exact energy balance |
| `LiquidModules.ROModule` | Hollow fiber reverse osmosis (seawater) | Solution-diffusion, concentration polarization, permeate pressure build-up, axial or radial flow |
| `Components.*` | Dual-module humidity pump (DMHP) for industrial drying | Implementation of Oh et al. (2025) |

All modules let you choose which side carries the feed, counter- or co-current flow, cross-flow end zones,
and the correlations used. They check their own assumptions while running.

## Contents

1. [What is a hollow fiber module?](#1-what-is-a-hollow-fiber-module)
2. [How the library models it](#2-how-the-library-models-it)
3. [The library in OpenModelica](#3-the-library-in-openmodelica)
4. [Installation](#4-installation)
5. [Using it in OMEdit](#5-using-it-in-omedit)
6. [Writing your own model](#6-writing-your-own-model)
7. [Using it from Python](#7-using-it-from-python)
8. [Equations](#8-equations)
9. [Assumptions and automatic checks](#9-assumptions-and-automatic-checks)
10. [Validation](#10-validation)
11. [Repository layout](#11-repository-layout)
12. [Credits, references and license](#12-credits-references-and-license)

---

## 1. What is a hollow fiber module?

A **hollow fiber** is a membrane shaped like a drinking straw, typically 0.1 to 3 mm across. Its wall does the
separating. Depending on the application it is a dense polymer skin on a porous support (gas separation,
reverse osmosis) or a porous hydrophobic wall that only lets vapour through (membrane distillation).

A **module** packs thousands to millions of these fibers in parallel inside a cylindrical **shell**. Both
ends of the bundle are cast in resin (the **tube sheets**, or potting), which seals the space between the
fibers from the **headers** at each end. That leaves two separate flow paths:

- the **lumen** side: inside the fibers, entering and leaving through the headers;
- the **shell** side: outside the fibers, entering and leaving through side **ports** on the shell.

One side carries the feed and the other the permeate (or a sweep, a vacuum, or a cooling stream). What makes
the geometry attractive is the area: a module the size of a forearm can hold 10-100 m² of membrane.

<table>
<tr>
<td width="56%"><img src="docs/images/paper_dibrov2019_module_photo.png" alt="Photograph of a polysulfone hollow fiber air-separation element with feed inlet, permeate outlet, retentate outlet and polyurea potting labelled"></td>
<td width="44%"><img src="docs/images/paper_dibrov2019_fiber_sem.png" alt="Scanning electron micrographs of hollow fiber cross-sections, about 100 micrometres scale, and a close-up of the thin selective layer on the porous structure"></td>
</tr>
<tr>
<td><sub>A real element: 8000 polysulfone fibers, 2.75 m², feed in the bores, permeate from a side port. This exact
element is one of the validation cases (section 10). From Dibrov et al. (2019), Fig. 3, CC BY 4.0.</sub></td>
<td><sub>The fibers themselves, under the electron microscope (scale bars 100 µm and 1 µm): a dense selective skin
on a porous support. From Dibrov et al. (2019), Fig. 4, CC BY 4.0.</sub></td>
</tr>
</table>

<p align="center">
  <img src="docs/images/paper_cancilla2022_module_schematic.png" alt="Schematic of a hemodialysis hollow fiber module: blood flows through the fibers between caps, dialysate enters and leaves through side ports near the epoxy potting" width="75%"><br>
  <sub>The same layout in medicine: a hemodialyser. Blood flows in the fibers, dialysate counter-current on the shell
  side. From Cancilla et al. (2022), Fig. 1, CC BY 4.0.</sub>
</p>

<p align="center">
  <img src="docs/images/bundle_cross_section.svg" alt="Left: random packing of fibers inside the shell, coloured by local packing, with the low-density wall annulus. Middle: one fiber with lumen, dense skin, porous support, d_i and d_o. Right: five parallel shell channels with different packing and flow" width="100%">
</p>

Four numbers describe a bundle: the shell diameter $d_{sh}$, the fiber outer and inner diameters $d_o$, $d_i$,
and the packing fraction $\Phi = n_f d_o^2 / d_{sh}^2$ (the fraction of the cross-section the fibers take up).
Fibers are never perfectly evenly spaced, and that matters for the shell side (section 2).

---

## 2. How the library models it

### Across the wall

Every module is split along the fibers into `n` segments. In each segment the library solves the local
transport problem across the fiber wall: a boundary layer (film) on each side, in series with the membrane.
The films cause **polarization**: the conditions right at the membrane are worse than in the bulk streams.

<p align="center">
  <img src="docs/images/fiber_transport.svg" alt="Profiles across one fiber wall for gas separation (partial pressure), membrane distillation (temperature) and reverse osmosis (salt concentration), showing film, membrane and polarization" width="100%">
</p>

### Along the module

The local fluxes are then integrated along the fibers. Co-current flow is a single march. Counter-current flow is a
boundary-value problem, because the permeate leaves at the end where the feed enters. The library solves it as a
fixed point with Newton/Broyden (gas) or by shooting (liquids).

<p align="center">
  <img src="docs/images/flow_patterns.svg" alt="Four flow arrangements: counter-current, co-current, long module with cross-flow end zones, and thin disk solved as full 2-D cross flow" width="100%">
</p>

### Why the shell side needs extra care

The lumen side is easy: every fiber is the same tube. The shell side is not. The shell fluid enters through a
side port, so near each port it flows **across** the fibers before turning to flow **along** them. And it
takes the easy paths through loosely packed regions and the gap at the wall. CFD of real modules shows both
effects clearly:

<table>
<tr>
<td width="48%"><img src="docs/images/paper_cancilla2022_shell_velocity_long.png" alt="CFD maps of shell-side velocity and concentration in a long module for four port arrangements; high velocity near the ports"></td>
<td width="52%"><img src="docs/images/paper_cancilla2022_shell_velocity_short.png" alt="CFD maps for a short, wide module: much of the bundle is nearly stagnant and the flow hugs the ports"></td>
</tr>
<tr>
<td><sub><b>Long module:</b> shell-side velocity (a-d) and concentration (e-h) for different port layouts. The flow
concentrates near the ports (red) before it becomes axial. Cancilla et al. (2022), Fig. 9, CC BY 4.0.</sub></td>
<td><sub><b>Short, wide module:</b> most of the bundle is nearly stagnant (dark blue) while the flow hugs the ports.
A 1-D axial model gets this badly wrong. Cancilla et al. (2022), Fig. 10, CC BY 4.0.</sub></td>
</tr>
</table>

The library handles this in three ways (details in [`docs/V03_SHELL_SIDE.md`](docs/V03_SHELL_SIDE.md)):

1. **Cross-flow end zones** (`crossFlowEnds = true`): segments within about ½ d_sh of a port use a cross-flow
   correlation and cross-flow heat exchange.
2. **Thin disks**: when the two end zones meet (L ≤ d_sh), the module is solved as a true cross-flow device
   on a 2-D grid, in a single sweep. Solved 1-D, the same disk underpredicts membrane distillation flux by
   32-47 %, and the library warns if you try.
3. **Maldistribution**: an empirical factor, or a calculated model that splits the shell into a wall
   annulus plus channels with random-packing statistics, at equal pressure drop.

### How the pieces fit

<p align="center">
  <img src="docs/images/library_structure.svg" alt="Library structure: your model uses GasModules, LiquidModules or Components, which are built on Media, Correlations and Functions" width="100%">
</p>

---

## 3. The library in OpenModelica

Screenshots from OMEdit 1.27.2 with this library loaded.

<p align="center">
  <img src="docs/images/omedit_gas_example.png" alt="OMEdit diagram of the CO2/CH4 example: gas source, membrane module, retentate and permeate sinks, closed end" width="100%"><br>
  <sub><code>Examples.CO2CH4RealGas</code>: feed source → gas module → retentate and permeate. The module icon shows the
  shell, potted headers, fibers and shell ports.</sub>
</p>

<p align="center">
  <img src="docs/images/omedit_dmhp_system.png" alt="OMEdit diagram of the dual-module humidity pump: air source, dryer, dehumidification module, compressor, rejection module, vacuum pump, ambient air, heater, sinks" width="100%"><br>
  <sub><code>Examples.DMHP_Nominal</code>: a complete system, the dual-module humidity pump of Oh et al. (2025).</sub>
</p>

<table>
<tr>
<td width="50%"><img src="docs/images/omedit_parameters_general.png" alt="Parameter dialog, General tab: gas mixture, geometry, membrane"></td>
<td width="50%"><img src="docs/images/omedit_parameters_shellside.png" alt="Parameter dialog, Shell side tab: cross-flow end zones and maldistribution options"></td>
</tr>
<tr>
<td><sub>Double-click a module to set it up. Parameters are grouped in tabs: General, Physics, Numerics, Shell side.</sub></td>
<td><sub>The Shell side tab: end zones, thin-disk mode and both maldistribution methods.</sub></td>
</tr>
</table>

<p align="center">
  <img src="docs/images/omedit_results.png" alt="OMEdit variables browser after simulation, showing stage cut, permeate and retentate composition, retentate temperature and balance errors" width="80%"><br>
  <sub>After simulating, the variables browser shows the results. Here: stage cut 0.372, 75.6 % CO₂ in the permeate,
  retentate cooled to 16.8 °C by Joule-Thomson expansion, and mass and energy balances closed to 1e-16 and 4e-10.</sub>
</p>

---

## 4. Installation

### Step 1: install OpenModelica (free)

| System | How |
|---|---|
| **Windows** | Download the installer from [openmodelica.org/download/download-windows](https://openmodelica.org/download/download-windows/) and run it. Alternative without admin rights: `openmodelicaup` (instructions on the same page). |
| **Linux (Ubuntu/Debian)** | Add the OpenModelica apt repository and `sudo apt install openmodelica`. The exact commands are on [openmodelica.org/download/download-linux](https://openmodelica.org/download/download-linux/). |
| **Linux, any distribution (conda)** | `conda install -c conda-forge openmodelica` (this is what the library was developed and tested with) |
| **macOS** | Only pre-release and nightly builds are offered: see [openmodelica.org/download/download-mac](https://openmodelica.org/download/download-mac/). You also need the Xcode command-line tools (`xcode-select --install`). On a Mac, a Linux virtual machine (or OpenModelica's Docker images) with the stable release is the safer choice. |

The library was tested with OpenModelica **1.27.2** and the Modelica Standard Library (MSL) **4.0.0**. OMEdit loads
the MSL by itself. If it is missing, install it with *File > Manage Libraries > Install Library > Modelica 4.0.0*,
or in a script with `installPackage(Modelica, "4.0.0")`.

### Step 2: get the library

```bash
git clone https://github.com/vortex24nair/HollowFiber.git
```

or download the ZIP from the repository page (*Code > Download ZIP*) or from the *Releases* page, and unzip it.
The library is the `HollowFiber/` folder; its entry point is `HollowFiber/package.mo`.

### Step 3: load it

- **Once:** in OMEdit, *File > Open Model/Library File(s)* and pick `HollowFiber/package.mo`.
- **Every time OMEdit starts:** *Tools > Options > Libraries > User Libraries > Add*, and enter the path to
  `HollowFiber/package.mo`.
- **For scripts:** add the folder that contains `HollowFiber/` to the `MODELICAPATH` environment variable, then
  `loadModel(HollowFiber)` works anywhere.

---

## 5. Using it in OMEdit

1. In the *Libraries* browser, open **HollowFiber > Examples** and double-click an example (start with
   `CO2CH4RealGas`, `SeawaterDCMD` or `ThinDiskDCMD`).
2. Press **Simulate** (the green arrow). The models are steady-state, so the simulation is instantaneous: every
   variable is constant in time.
3. In the *Variables* browser (right), type a name in the filter box. Regular expressions work, for example
   `stageCut|y_perm|BalanceError`.
4. To change the design, go back to *Modeling*, double-click the module and edit the parameters, then simulate
   again. The description next to each parameter says what it does.
5. To build your own system, create a new model (*File > New > Model*), drag a source, a module and sinks from the
   library onto the diagram, and connect outlet ports to inlet ports.

Ports are one-way (a filled circle is an inlet, an open circle an outlet). Gas modules use the green
multicomponent ports, liquid modules the blue ones. The two don't connect to each other. A permeate side that has
no sweep gets a `ClosedEnd`, which only sets the permeate pressure.

### Command line

```bash
omc HollowFiber/Resources/Scripts/runExamples.mos
```

simulates the main examples and prints their key results.

---

## 6. Writing your own model

A model is a few declarations and `connect` statements. This one is a membrane-distillation module with the hot
brine on the shell side, cold distillate in the fibers and cross-flow end zones (tested, see the output below):

```modelica
model MyDCMD "Brine on the shell side, cold distillate in the fibers, cross-flow ends"
  HollowFiber.LiquidModules.LiquidSource brine(T=338.15, V_flow=0.5/3600, w_s=0.035);
  HollowFiber.LiquidModules.LiquidSource cold(T=293.15, V_flow=0.3/3600, w_s=0);
  HollowFiber.LiquidModules.DCMDModule md(
    n_f_user=400, d_sh=0.05, d_o=1.0e-3, d_i=0.6e-3, Lf=0.3,
    feedInLumen=false, counterCurrent=true, crossFlowEnds=true,
    eps_p=0.7, d_pore=0.2e-6);
  HollowFiber.LiquidModules.LiquidSink brineOut;
  HollowFiber.LiquidModules.LiquidSink distillate;
equation
  connect(brine.outlet, md.feedIn);
  connect(cold.outlet, md.permIn);
  connect(md.feedOut, brineOut.inlet);
  connect(md.permOut, distillate.inlet);
  annotation (experiment(StopTime=1));
end MyDCMD;
```

Result: `md.J_total` = 0.71 g/s (6.7 kg/(m² h) on the outer area), brine leaves at 57.3 °C,
`md.energyBalanceError` = 2e-13.

Useful outputs on every module: `massBalanceError`, `energyBalanceError` (gas, DCMD), the Reynolds numbers and
flow regimes on both sides, `lumenEntrance` (entrance lengths), `crossFlowFraction`, `shellFlowFraction[]`.

---

## 7. Using it from Python

You need OpenModelica (omc on the PATH) and Python 3. Two ready-made scripts are in
[`examples/python/`](examples/python).

### With OMPython (convenient)

```bash
pip install OMPython
python examples/python/run_with_ompython.py
```

```python
from OMPython import ModelicaSystemOMC          # OMPython >= 4.1 (the script also handles older versions)

m = ModelicaSystemOMC()
m.sendExpression('loadModel(Modelica, {"4.0.0"})')
m.sendExpression('loadFile("HollowFiber/package.mo")')      # use the absolute path in your scripts
m.model(model_name="HollowFiber.Examples.CO2CH4RealGas")
m.simulate()
print(m.getSolutions(["mod.stageCut", "mod.y_perm[1]"]))

m.setParameters(**{"mod.L": 0.8, "mod.d_sh": 0.04})        # no recompilation
m.simulate()
```

Output of the script:

```
default (Peng-Robinson)      stageCut=0.3721  y_perm[1]=0.7563  y_ret[1]=0.02956  T=290    energyBalanceError=3.889e-10
L = 0.8 m, d_sh = 4 cm       stageCut=0.6405  y_perm[1]=0.4582  y_ret[1]=0.01821  T=277.4  energyBalanceError=3.336e-10
```

Load the package with `loadFile` as shown. OMPython 4.1's `model_file=` argument copies a single file to a
temporary folder, which breaks multi-file packages like this one.

### Fast parameter sweeps (no OMPython needed)

[`examples/python/parameter_sweep.py`](examples/python/parameter_sweep.py) compiles a model once with `omc`, then
reruns the executable with `-override` for every point (a fraction of a second each) and reads the result file
with SciPy:

```bash
pip install numpy scipy matplotlib
python examples/python/parameter_sweep.py
```

```
  L, m  stage cut  CO2 in permeate  CO2 in retentate  T_ret, C
  0.10      0.166            0.879            0.1852     24.97
  0.40      0.372            0.756            0.0296     16.82
  0.70      0.461            0.640            0.0092     13.65
  1.00      0.536            0.549            0.0127     10.70
```

(The retentate CO₂ passes through a minimum near 0.7 m: beyond that, methane permeates faster than the
remaining CO₂.) The `build()` and `run()` functions in that script work for any model in the library.

---

## 8. Equations

Symbols: $f$ fugacity, $y$ mole fraction, $p$ pressure, $T$ temperature, $A$ area, $k$ film mass-transfer
coefficient, $h$ heat-transfer coefficient, $Re$, $Sc$, $Pr$, $Gz$ the usual dimensionless groups,
$d_h$ hydraulic diameter. Subscripts: $f$ feed, $p$ permeate, $m$ at the membrane surface.

<details>
<summary><b>Discretization and solvers</b></summary>

The fiber length is split into `n` segments (default 20-40). In each segment the local fluxes are computed from
the states at the segment and integrated along the flow:

- **Co-current:** one march from the feed inlet.
- **Counter-current, gas:** one sweep marches the feed forward against the current permeate profile, then
  integrates the permeate backward from its closed or sweep end. The permeate profile $x$ is solved as a fixed
  point $x = G(x)$: 8 relaxation sweeps, a finite-difference Jacobian, then Broyden updates with line search
  (refreshing the Jacobian when Broyden stalls). Tolerance 1e-8 of the feed flow.
- **Counter-current, liquids:** Newton shooting on the permeate outlet state.
- **Thin disks (full cross flow):** an `nCross` × `n` grid, solved cell by cell in one sweep (both streams are
  one-directional).
- **Segment flux limiting (gas):** $N_i$ is multiplied by $(1-e^{-NTU})/NTU$ with $NTU = K_i\,\Delta A / C_{feed}$, the
  exact depletion within a segment. A segment that would remove more than 10 % of a species is split into up to
  64 sub-steps.
- **DCMD element update:** second-order (Heun) with sub-steps from the element NTU, and an ε-NTU cap for elements
  that are thermally unresolved.

</details>

<details>
<summary><b>Gas module: flux, energy, pressure drop</b></summary>

Flux of species $i$ through a segment (outer-area basis):

$$
N_i = K_i \left(f_{i,f} - f_{i,p}\right) \Delta A,
\qquad
\frac{1}{K_i} = \frac{1}{Q_i(T)} + \frac{R T_f}{k_{f,i}} \frac{d_o}{d_f} + \frac{R T_p}{k_{p,i}} \frac{d_o}{d_p}
$$

with the fugacity $f_i = y_i \varphi_i p$ from Peng-Robinson (or $y_i p$ with `useFugacity = false`), and an
Arrhenius permeance

$$
Q_i(T) = Q_{i,\mathrm{ref}} \exp\left[-\frac{E_{a,i}}{R}\left(\frac{1}{T} - \frac{1}{T_\mathrm{ref}}\right)\right].
$$

$d_f$, $d_p$ are the diameters on the feed and permeate sides ($d_i$ for the lumen, $d_o$ for the shell). The two
film terms are concentration polarization; each can be switched off (`feedFilm`, `permeateFilm`).

**Energy.** Both streams carry real-gas enthalpy flows (ideal-gas part plus Peng-Robinson departure). Each
permeating species carries its partial molar enthalpy $\bar h_i$ from the side it leaves, so Joule-Thomson
cooling comes out of the balance without a separate model. Heat through the wall uses ε-NTU per segment with

$$
\frac{1}{U} = \frac{d_o}{d_i h_{lu}} + \frac{d_o \ln(d_o/d_i)}{2 k_{wall}} + \frac{1}{h_{sh}}.
$$

**Pressure drop** on both sides: $\dfrac{dp}{dz} = \dfrac{f_D}{d_h}\dfrac{\rho u^2}{2}$, with the Churchill
friction factor (laminar to turbulent).

</details>

<details>
<summary><b>Real gas: Peng-Robinson</b></summary>

$$
p = \frac{RT}{v - b} - \frac{a\,\alpha(T)}{v^2 + 2bv - b^2},
\qquad
a = 0.45724\frac{R^2T_c^2}{p_c},\quad b = 0.07780\frac{RT_c}{p_c},
$$

$$
\alpha = \left[1 + \kappa\left(1 - \sqrt{T/T_c}\right)\right]^2,\quad \kappa = 0.37464 + 1.54226\,\omega - 0.26992\,\omega^2,
$$

with van der Waals mixing ($a_m = \sum_i\sum_j y_i y_j \sqrt{a_i a_j}(1 - k_{ij})$, $b_m = \sum_i y_i b_i$). The cubic
is solved analytically. The fugacity coefficients and the enthalpy departure follow from the same expressions; the
partial molar departure is taken by finite differences. A liquid-like root with lower Gibbs energy triggers the
condensation warning. Viscosity: Wilke mixing with the Jossi-Stiel-Thodos dense-gas correction; conductivity:
Mason-Saxena; diffusivity: Fuller.

</details>

<details>
<summary><b>Membrane distillation (DCMD)</b></summary>

The two membrane surface temperatures follow from the heat balance across feed film, membrane and permeate film:

$$
h_f a_f (T_f - T_{fm}) \;=\; J\,h_{fg} + \frac{k_m}{\delta}(T_{fm} - T_{pm}) \;=\; h_p a_p (T_{pm} - T_p),
$$

where $a_f$, $a_p$ are the area ratios of each surface to the log-mean area. The vapour flux is

$$
J = C\left[a_w(w_{fm})\,p_{sat}(T_{fm}) - p_{sat}(T_{pm})\right],
\qquad
\frac{1}{C} = \frac{1}{C_K} + \frac{1}{C_M},
$$

$$
C_K = \frac{2}{3}\frac{\varepsilon r}{\tau \delta}\sqrt{\frac{8M}{\pi R T}},
\qquad
C_M = \frac{\varepsilon}{\tau\delta}\frac{pD}{p_{a,lm}}\frac{M}{RT},\quad pD = 1.895\times10^{-5}\,T^{2.072}\ \mathrm{Pa\,m^2/s}.
$$

Salt polarization on the feed side: $w_{fm} = w_f \exp\left(J/(\rho k_f)\right)$; water activity $a_w$ from the
Pitzer model. Tortuosity (default) $\tau = \varepsilon / \left(1 - (1-\varepsilon)^{1/3}\right)$; membrane conductivity
(default) $k_m = (1-\varepsilon) k_{polymer} + \varepsilon k_{air}$.

**Energy balance (exact).** The enthalpy moved from feed to permeate is the heat flux plus the sensible enthalpy
of the vapour, $E = q + J\,h_l(T_{fm})$, with $q = J h_{fg} + (k_m/\delta)(T_{fm} - T_{pm})$. Both streams are
marched in enthalpy, so `energyBalanceError` closes to machine precision.

</details>

<details>
<summary><b>Reverse osmosis</b></summary>

Solution-diffusion with film-theory polarization, solved together in each segment:

$$
J_w = A\left[\Delta P - \pi(c_m) + \pi(c_p)\right],\qquad J_s = B\,(c_m - c_p),
$$

$$
c_p = \frac{B\,c_m}{J_w + B},\qquad c_m = c_p + (c_b - c_p)\,\exp\!\left(\frac{J_w}{k}\right),
\qquad \pi = -\frac{RT}{\bar V_w}\ln a_w .
$$

**Permeate pressure.** With shell feed, the permeate builds up pressure inside the bores (Hagen-Poiseuille per
fiber); with lumen feed, the shell-side Darcy-Weisbach law is used instead:

$$
\frac{dp_b}{dz} = \frac{128\,\mu\,Q_{fiber}}{\pi d_i^4}.
$$

This is solved by shooting on the closed-end bore pressure or on the total permeate flow.

**Radial-flow and cross-flow modules** (Sekino 1995): the feed state is uniform along each fiber, so the bore
build-up has the exact Hermans/Orofino solution

$$
A_{eff} = A\,\frac{\tanh(aL)/(aL)}{1 + K R_s},\qquad a^2 = \frac{128\,\mu\,d_o A}{d_i^4},\qquad
K = \frac{\pi d_o A \tanh(aL)}{a},\qquad R_s = \frac{128\,\mu L_S}{\pi d_i^4},
$$

with $L_S$ the fiber length in the tube sheet. Mass transfer: $Sh = 0.048\,Re^{0.6}Sc^{1/3}$ (interstitial velocity,
$d_o$); shell pressure drop: Ergun.

</details>

<details>
<summary><b>Correlations (all selectable)</b></summary>

**Lumen** (`lumenModel = Auto`, default): laminar below Re 2300 with the VDI combined developing + developed form,
Gnielinski above 1e4, blended in between:

$$
Nu_{lam} = \left[3.66^3 + 0.7^3 + \left(1.615\,Gz^{1/3} - 0.7\right)^3\right]^{1/3},\quad Gz = Re\,Pr\,\frac{d}{L},
$$

$$
Nu_{turb} = \frac{(f/8)(Re - 1000)\,Pr}{1 + 12.7\sqrt{f/8}\,(Pr^{2/3} - 1)}\left[1 + \left(\frac{d}{L}\right)^{2/3}\right],
\quad f = (0.790\ln Re - 1.64)^{-2}.
$$

Options: `Leveque` ($Sh = 1.62\,Gz^{1/3}$), `FullyDeveloped` (3.66), `Gnielinski`, `UserConstant`.
Mass transfer uses the same forms with $Sc$ in place of $Pr$.

**Shell, axial flow** ($Re$ on the shell hydraulic diameter $d_h$):

| `shellModel` | Correlation | Range |
|---|---|---|
| `Costello` (gas default) | $Sh = (0.53 - 0.58\Phi)\,Re^{0.53}Sc^{0.33}$ | Φ 0.04-0.4, Re 21-324 |
| `PrasadSirkar` (RO default) | $Sh = 5.85(1-\Phi)(d_h/L)\,Re^{0.6}Sc^{0.33}$ | Φ 0.04-0.4, Re < 500 |
| `Hylle` (DCMD default) | $Nu = 0.13\,Re^{0.64}Pr^{0.38}$ | Re 100-2000 |

**Shell, cross flow** (end zones and thin disks; $Re$ on $d_o$ and the frontal velocity):

| `crossModel` | Correlation |
|---|---|
| `YangCussler` (default) | $Sh = 1.38\,Re^{0.34}Sc^{0.33}$ |
| `Zukauskas` | $Nu = C\,Re^m Pr^{0.36}$, C/m = 0.9/0.4 (Re < 100), 0.52/0.5 (< 1000), 0.27/0.63 |
| `Sekino` | $Sh = 0.048\,Re_i^{0.6}Sc^{1/3}$, $Re_i = Re/(1-\Phi)$ |

**Friction** (Churchill, all regimes): $f = 8\left[(8/Re)^{12} + (A+B)^{-1.5}\right]^{1/12}$ with
$A = \left[2.457\ln\left(1/((7/Re)^{0.9} + 0.27\,\epsilon/d)\right)\right]^{16}$, $B = (37530/Re)^{16}$.
**Ergun** across a fiber bed:
$\dfrac{dp}{dx} = 150\dfrac{(1-\varepsilon)^2}{\varepsilon^3}\dfrac{\mu u}{d_o^2} + 1.75\dfrac{1-\varepsilon}{\varepsilon^3}\dfrac{\rho u^2}{d_o}$.

</details>

<details>
<summary><b>Cross-flow end zones and thin disks</b></summary>

Segments whose midpoint lies within `endZoneLength` (default ½ d_sh) of either end use the frontal velocity
$u_c = \dot V_{shell}/(d_{sh} L_{end})$, the cross-flow correlation on $d_o$, and (gas) the cross-flow ε-NTU
relation with the shell stream mixed.

When $2L_{end} \ge L$ the module is a cross-flow device. The bundle is mapped onto an equal-area rectangle
(path $\pi d_{sh}/4$ across, width $d_{sh}$, height $L$) and divided into `nCross` columns × `n` rows. Each column
holds $n_f/n_{Cross}$ fibers and $1/n_{Cross}$ of the lumen flow; each row carries $1/n$ of the shell flow. Cell
$(i, j)$ needs the shell row $j$ after column $i-1$ and the lumen column $i$ after row $j-1$, so a single sweep
solves the grid. Outlets are mixed by mass, species and enthalpy.

</details>

<details>
<summary><b>Shell-side maldistribution</b></summary>

**Empirical:** `shellTransferFactor` multiplies every shell Sh and Nu; `effectiveAreaFraction` scales the active area.

**Calculated** (`nChannels` > 1): channel 1 is the wall annulus of thickness `wallGap` + $d_o/2$, where fiber
centres cannot reach the wall, so the outer layer holds fibers at half the bulk density. The bulk channels have
packing fractions at the quantiles of a normal distribution with relative spread

$$
\frac{\sigma_\Phi}{\Phi} = \sqrt{\frac{S(0)}{N}},\qquad S(0) = \frac{(1-\Phi)^3}{1+\Phi}
$$

(the 2-D hard-disk structure factor), where $N$ is the number of fibers in a statistical cell (`fibersPerCell`).
The shell flow divides so that every channel has the same pressure gradient; the lumen flow divides by fiber
count. Each channel is solved as its own module and the outlets are mixed.

`fibersPerCell = 1` is the published no-lateral-mixing approach (Chen and Hlavacek 1994) and an upper bound on the
loss. `fibersPerCell ≤ 0` sets the cell from molecular lateral mixing: $N = \Phi(2\ell)^2/d_o^2$ with
$\ell = \sqrt{D_T L / u}$. This is the library's own estimate, not a published model.

</details>

<details>
<summary><b>Entrance length</b></summary>

For the stream inside the fibers, `lumenEntrance` reports $Re$, $Gz_{mass} = Re\,Sc\,d_i/L$,
$Gz_{heat} = Re\,Pr\,d_i/L$, and the developing fraction of the fiber for velocity, concentration and
temperature ($0.05\,Re\,d_i/L$, $0.05\,Re\,Sc\,d_i/L$, $0.05\,Re\,Pr\,d_i/L$, capped at 1). The `Auto` lumen correlation
already includes the developing region. A warning fires if you force `FullyDeveloped` while more than 30 % of the
fiber is developing, or `Leveque` while less than 10 % is.

</details>

<details>
<summary><b>Dual-module humidity pump (v0.1 components)</b></summary>

The DMHP components implement Oh et al. (2025) equation by equation: dryer, dehumidification module (Lévêque
lumen transfer, porous + dense layer permeability, log-mean driving force), water-vapour compressor, rejection
module with cross-flow end zones, vacuum pump, HRV and heater, and the system SMER. The full equation map, with the
paper's equation numbers, and a worked example are in [`docs/THEORY.md`](docs/THEORY.md).

</details>

---

## 9. Assumptions and automatic checks

**Assumptions** (each one can be changed through a parameter unless noted):

1. Steady state. Plug flow on each side within a segment (radial gradients only through the film coefficients).
2. Shell side: axial by default; cross-flow end zones, full 2-D cross flow and maldistribution channels are
   options. Flow around the circumference and the distribution from a single port into the bundle are not
   modelled (not changeable).
3. Gas permeance does not depend on pressure (no plasticization or competitive sorption); temperature dependence
   is Arrhenius (`Ea`, default 0).
4. Liquids use IAPWS-fitted water properties with linear salinity corrections; Peng-Robinson is used only for gases.
5. DCMD: the pores hold air at `p_pore`; mass transfer is Knudsen plus molecular diffusion in series.
6. RO: isothermal within the module; A and B can follow μ(25 °C)/μ(T) (`tempCorrection`, an assumption, since
   Sekino gives no temperature law).
7. Ideal-gas cp fits, valid 200-800 K (temperatures are kept in that range).
8. The DMHP components carry the assumptions of Oh et al. (2025), plus a few additions listed in `docs/THEORY.md`.

**Checks while running.** Warnings never stop the simulation; they appear in the simulation log.

| Check | Trigger |
|---|---|
| Flow regime | Re on every side and segment; `Auto` correlations switch laminar / transitional / turbulent |
| Correlation range | shell Re or packing outside the published range |
| Condensation | liquid-like Peng-Robinson root with lower Gibbs energy, or water vapour above saturation |
| Dense or near-critical gas | Z < 0.3 |
| Compressibility of the pressure-drop law | Mach number > 0.3 |
| Feed exhaustion | stage cut > 0.95 |
| RO polarization | modulus > 1.5 |
| Entrance region vs. chosen lumen correlation | see the entrance-length section |
| Disk-like module solved 1-D | L ≤ d_sh with `crossFlowEnds = false` |
| Balances and convergence | mass or energy error above 1e-4; solver residual above tolerance |

---

## 10. Validation

Every number below comes from running the library in OpenModelica. "Blind" means nothing was fitted to the data.
The scripts that reproduce everything are in [`validation/`](validation); the full report is
[`docs/VALIDATION.md`](docs/VALIDATION.md).

<p align="center">
  <img src="docs/images/validation_summary.png" alt="Four validation panels: DCMD flux parity (R2 0.984), DCMD outlet temperatures, RO permeate parity with and without polarization, vacuum dehumidification outlet humidity vs velocity" width="100%">
</p>

| Application | Data | Result |
|---|---|---|
| Membrane distillation | Hylle et al. 2023, 14 runs, blind | R² 0.984 for flux (mean error 5.5 %); outlet temperatures R² 0.977 / 0.967 |
| Reverse osmosis | Sekino 1995 (Toyobo HR8355), 16 points, blind | permeate flow within 6.5 % mean, salt passage within 8.8 % mean |
| Gas separation | Dibrov et al. 2019 element, 4 runs | from pure-gas permeances −20 % (the element's selectivity drops in mixed gas); with the measured mixed-gas permeances within 1-6 % on 3 of 4 runs |
| Vacuum dehumidification | Bui et al. 2022 via Oh et al. 2025 | covers the measured range, mean error 0.9 g/kg (velocity pairing assumed) |
| Real gas | CoolProp reference equation of state | Z within 2.7 %, fugacity within 3.9 % up to 100 bar |
| DMHP | Oh et al. 2025 | reproduces the paper's pressure ratios and vapour balance |

**Numerical verification** (`validation/stress_tests.py`): 24 combinations of feed side, flow direction and
end zones; thin disks; 0.5 m "dinner plate" modules; grid convergence; and two independent references. All
converge; mass balances close to 1e-14 and energy balances to 6e-9. DCMD in its heat-exchanger limit matches the
analytic ε-NTU within 0.01-0.12 % (counter, co and cross flow), and the 2-D gas solver matches a separately coded
integration within 0.12 %.

---

## 11. Repository layout

```
HollowFiber/                 the Modelica library (load HollowFiber/package.mo)
  GasModules.mo              gas/vapour module, sources, sinks
  LiquidModules.mo           DCMD and RO modules, liquid sources and sinks
  Media.mo                   Peng-Robinson, transport properties, IAPWS water fits, Pitzer NaCl
  Correlations.mo            friction, Sh/Nu, cross flow, entrance length, packing statistics
  Components.mo, Functions.mo, Interfaces.mo   DMHP components (v0.1)
  Icons.mo                   component graphics
  Examples.mo                examples, Validation and Verification models
  Resources/Scripts/runExamples.mos
docs/
  THEORY.md                  DMHP equations step by step, worked example
  V02_MODULES.md             gas, DCMD and RO modules, override table, property accuracy
  V03_SHELL_SIDE.md          feed side, end zones, thin disks, maldistribution, entrance length
  VALIDATION.md              full validation report
  images/                    figures (make_diagrams.py and make_validation_figure.py regenerate ours)
examples/python/             OMPython example and fast parameter sweep
validation/                  scripts that reproduce every validation and stress test
```

---

## 12. Credits, references and license

**Figures from published papers,** used under the Creative Commons Attribution 4.0 license
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)), cropped from the publishers' files, otherwise unchanged:

- `paper_dibrov2019_module_photo.png` (Fig. 3) and `paper_dibrov2019_fiber_sem.png` (Fig. 4): G. Dibrov, M. Ivanov,
  M. Semyashkin, V. Sudin, N. Fateev, G. Kagramanov, *Elaboration of High Permeable Macrovoid Free Polysulfone
  Hollow Fiber Membranes for Air Separation*, Fibers 7 (2019) 43, [doi:10.3390/fib7050043](https://doi.org/10.3390/fib7050043).
- `paper_cancilla2022_module_schematic.png` (Fig. 1), `paper_cancilla2022_shell_velocity_long.png` (Fig. 9) and
  `paper_cancilla2022_shell_velocity_short.png` (Fig. 10): N. Cancilla, L. Gurreri, G. Marotta, M. Ciofalo,
  A. Cipollina, A. Tamburini, G. Micale, *Performance Comparison of Alternative Hollow-Fiber Modules for Hemodialysis
  by Means of a CFD-Based Model*, Membranes 12 (2022) 118,
  [doi:10.3390/membranes12020118](https://doi.org/10.3390/membranes12020118).

All other figures (diagrams, screenshots, charts) were made for this library.

**Main references**

- J. Oh, A.J. Fix, M.A. Rahman, D. Ziviani, J.E. Braun, D.M. Warsinger, Dual-module humidity pump with hollow fiber
  membranes for isothermal dehumidification in industrial drying, *Applied Thermal Engineering* 261 (2025) 125062.
- E. Hylle et al., *Energies* 16 (2023) 3447 (DCMD data and correlations).
- M. Sekino, Study of an analytical model for hollow fiber reverse osmosis module systems, *Desalination* 100 (1995) 85-97.
- M.-C. Yang, E.L. Cussler, Designing hollow-fiber contactors, *AIChE J.* 32 (1986) 1910-1916.
- V. Chen, M. Hlavacek, Application of Voronoi tessellation for modeling randomly packed hollow-fiber bundles,
  *AIChE J.* 40 (1994) 606-612.
- D.-Y. Peng, D.B. Robinson, A new two-constant equation of state, *Ind. Eng. Chem. Fundam.* 15 (1976) 59-64.
- Further references for each correlation are in `docs/V02_MODULES.md` and `docs/V03_SHELL_SIDE.md`.

**License:** BSD 3-Clause (see [`LICENSE`](LICENSE)). The library is independent work and is not affiliated with
the authors of the papers it uses.
