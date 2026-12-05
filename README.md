# Sand Hydraulic Transport Model — Modules 1–5

**Project:** Project 2 — Hydraulic transport of sand in a water pipeline  
**Model variant used:** values without parentheses: **50 tonnes/hour**, **100 km**, **200 μm**  
**Main program:** `sand_hydraulic_transport_final.py`

This README explains the program structure, input parameters, equations, optimization logic, output, assumptions, and limitations. It is intended for a reader who has not written the Python code.

---

## 1. What the program does

The program estimates the hydraulic conditions required to transport a specified sand mass flow through one or more parallel pipes. It then searches for designs that avoid deposition while satisfying the project's pipe-diameter and concentration limits.

It has five modules:

| Module | Purpose | Main outputs |
|---|---|---|
| 1 — Hydraulics | Converts the sand rate and mean concentration into water/slurry flow, velocity, Reynolds number, and water friction | `Q_s`, `Q_w`, `Q_m`, `v`, `Re`, `f_w` |
| 2 — Turian–Yuan | Determines the slurry flow regime and estimates the slurry friction factor | Six regime numbers, regime 0–3, `f_m` |
| 3 — Pressure and power | Calculates pressure gradient, total pressure drop, hydraulic power, shaft power, specific energy, and an indicative station count | `dp/dL`, `Δp`, `W_h`, `W`, `e` |
| 4 — Concentration profile | Estimates hindered settling, turbulent particle diffusion, and the vertical solids concentration profile | `v_t`, `u*`, `ε_s`, `P`, `c(y)` |
| 5 — Optimization | Searches pipe diameter, number of pipes, and concentration for the two project objectives | Minimum-water design and minimum-power design |

The program also creates four plots: a feasible-design water-flow map, a feasible-design power map, a pressure-gradient-versus-velocity plot, and vertical concentration profiles for the two selected designs.

## 2. Project data and model assumptions

### 2.1 Values from the selected project variant

| Quantity | Symbol | Value |
|---|---:|---:|
| Sand mass rate | `G_s` | 50 t/h |
| Pipeline length | `L` | 100 km |
| Mean particle diameter | `d` | 200 μm |
| Eddy-diffusivity coefficient | `ζ` | 0.1 |
| Permitted pipe diameter | `D` | 0.02–0.30 m |

### 2.2 Additional assumptions used by the code

| Parameter | Symbol / code name | Value | Comment |
|---|---|---:|---|
| Sand density | `SAND_DENSITY` | 2650 kg/m³ | Assumed quartz density |
| Water density | `WATER_DENSITY` | 998 kg/m³ | Water at approximately 20 °C |
| Dynamic viscosity | `WATER_VISCOSITY` | 0.001 Pa·s | Water at approximately 20 °C |
| Kinematic viscosity | `ν = μ/ρ_w` | Calculated | Used for particle Reynolds number |
| Gravity | `g` | 9.81 m/s² | Standard gravity |
| Pipe roughness | `PIPE_ROUGHNESS` | 0.000045 m | Assumed steel-pipe roughness |
| Pump efficiency | `η` | 0.70 | Assumed |
| Maximum concentration | `C_MAX` | 0.40 | Assumed optimization bound, not a universal physical limit |
| Durand factor | `F_L` | 1.20 | Assumed chart value; verify against the appropriate Durand chart |
| Velocity safety factor | `k_s` | 1.10 | Assumed design margin |
| Maximum pipes searched | `N_MAX` | 20 | Numerical search bound |
| Pressure per station | `p_max` | 100 bar | Used only for an indicative station count |

The code treats the solids concentration `C` as a **volume fraction** in ordinary hydraulic and concentration-profile equations (for example, `0.20` means 20 vol%). In the Turian–Yuan empirical correlations, it converts this to volume percent (`20`, not `0.20`). This distinction is essential.

### 2.3 Particle-property lookup

For the 200 μm case, the program uses the reference values in the project calculation scheme:

| Property | Value |
|---|---:|
| Particle Kármán number, `Λ` | 13.1 |
| Free-particle Reynolds number, `Re_∞` | 4.5 |
| Single-particle drag coefficient, `C_D` | 8.7 |
| Free settling velocity, `v_∞` | 0.022 m/s |

These are **looked up**, not recalculated by the current Python script. The script deliberately stops if a particle diameter other than 200 or 250 μm is selected without adding a validated property calculation or table entry.

---

## 3. Nomenclature

| Symbol | Meaning | SI unit |
|---|---|---|
| `G_s` | Sand mass flow rate | kg/s |
| `Q_s` | Sand volumetric flow rate | m³/s |
| `Q_w` | Water volumetric flow rate | m³/s |
| `Q_m` | Total mixture volumetric flow rate | m³/s |
| `C` | Mean volumetric solids concentration, as a fraction unless stated otherwise | — |
| `c(y)` | Local volumetric solids concentration at height `y` | — |
| `D` | Internal pipe diameter | m |
| `N` | Number of identical parallel pipes | — |
| `L` | Pipeline length | m |
| `d` | Mean particle diameter | m |
| `ρ_s`, `ρ_w` | Sand and water densities | kg/m³ |
| `s = ρ_s/ρ_w` | Relative density | — |
| `μ`, `ν` | Dynamic and kinematic water viscosity | Pa·s, m²/s |
| `v` | Mean mixture velocity in each pipe | m/s |
| `Re` | Pipe Reynolds number | — |
| `f_w` | Water Fanning friction factor | — |
| `f_m` | Slurry Fanning friction factor | — |
| `λ` | Darcy friction factor, `λ = 4 f` | — |
| `Fr` | Mixture Froude number used in the TY correlations | — |
| `R_ij` | Turian–Yuan regime number for transition `i → j` | — |
| `C_D` | Single-particle drag coefficient | — |
| `v_∞` | Free-particle terminal settling velocity | m/s |
| `v_t` | Hindered settling velocity at mean concentration | m/s |
| `Re_p` | Particle Reynolds number based on `v_t` | — |
| `τ_w` | Wall shear stress | Pa |
| `u*` | Friction velocity | m/s |
| `ε_s` | Turbulent particle diffusivity | m²/s |
| `P` | Settling-to-mixing parameter | — |
| `B` | Logistic profile constant | — |
| `Δp` | Pressure drop over the pipeline length | Pa |
| `W_h` | Hydraulic power | W |
| `W` | Pump shaft power | W |
| `η` | Pump efficiency | — |
| `F_L` | Durand coefficient | — |
| `k_s` | Velocity safety factor | — |

---

## 4. Equations used in the program

All equations below describe the current implementation. Empirical correlations and assumptions should be checked against the cited paper, course lecture notes, and the instructor's requirements before the results are treated as a final engineering design.

### Module 1 — Flow rates and basic hydraulics

**1. Convert sand mass rate to kg/s**

\[
G_s = \frac{50\times1000}{3600}
\]

**2. Sand volumetric flow rate**

\[
Q_s = \frac{G_s}{\rho_s}
\]

**3. Water and total slurry flow rates**

For mean volumetric solids concentration `C`:

\[
C = \frac{Q_s}{Q_m},\qquad Q_m=\frac{Q_s}{C}
\]

\[
Q_w = Q_m-Q_s
     = Q_s\frac{1-C}{C}
\]

**4. Flow split among parallel pipes**

For identical pipes sharing the total flow equally:

\[
Q_{m,\,pipe}=\frac{Q_m}{N}
\]

Pipe cross-sectional area and mean velocity are:

\[
A=\frac{\pi D^2}{4},\qquad
v=\frac{Q_m}{N A}
=\frac{4Q_m}{N\pi D^2}
\]

**5. Reynolds number**

\[
Re=\frac{\rho_w vD}{\mu}=\frac{vD}{\nu},
\qquad \nu=\frac{\mu}{\rho_w}
\]

**6. Water Fanning friction factor**

For laminar flow, the code uses:

\[
f_w=\frac{16}{Re}\qquad (Re<2300)
\]

For turbulent flow, it uses the Haaland explicit approximation for the Darcy factor:

\[
\frac{1}{\sqrt{\lambda_w}}=
-1.8\log_{10}\left[
\left(\frac{\epsilon/D}{3.7}\right)^{1.11}
+\frac{6.9}{Re}\right]
\]

and converts Darcy to Fanning:

\[
f_w=\frac{\lambda_w}{4}
\]

Here `ε` is the absolute pipe roughness. The code evaluates pure-water friction at the same velocity and in the same pipe as the slurry.

### Module 2 — Turian–Yuan flow regime and slurry friction

**7. Relative density and Froude number**

\[
s=\frac{\rho_s}{\rho_w}
\]

\[
Fr=\frac{v^2}{Dg(s-1)}
\]

**8. Turian–Yuan regime numbers**

The empirical form implemented is:

\[
R_{ij}=K_t\,C_{\%}^{\alpha_t}\,
 f_w^{\beta_t}\,C_D^{\gamma_t}\,Fr
\]

where `C_% = 100 C` is the solids concentration in **volume percent**. The six coefficient sets are:

| Transition number | Transition | `K_t` | `α_t` | `β_t` | `γ_t` |
|---|---|---:|---:|---:|---:|
| `R01` | Stationary bed → saltation | 31.93 | 1.083 | 1.064 | −0.0616 |
| `R12` | Saltation → heterogeneous | 2.411 | 0.2263 | −0.2334 | −0.3840 |
| `R23` | Heterogeneous → homogeneous | 0.2859 | 1.075 | −0.6700 | −0.9375 |
| `R13` | Saltation → homogeneous | 1.167 | 0.5153 | −0.3820 | −0.5724 |
| `R02` | Stationary bed → heterogeneous | 0.4608 | −0.3225 | −1.065 | −0.5906 |
| `R03` | Stationary bed → homogeneous | 0.3703 | 0.3183 | −0.8837 | −0.7496 |

The program applies the regime-selection logic from Table 6 in the project calculation scheme:

| Signs of (`R01−1`, `R12−1`, `R23−1`) | Additional test | Regime |
|---|---|---|
| −, −, − | — | 0 — stationary bed |
| +, −, − | — | 1 — saltation |
| +, +, − | — | 2 — heterogeneous suspension |
| +, +, + | — | 3 — homogeneous suspension |
| −, −, + or −, +, + | `R03 < 1` → 0; `R03 > 1` → 3 | 0 or 3 |
| −, +, − | `R02 < 1` → 0; `R02 > 1` → 2 | 0 or 2 |
| +, −, + | `R13 < 1` → 1; `R13 > 1` → 3 | 1 or 3 |

At an exact equality (`R = 1`), the Python implementation treats the corresponding sign as positive (`>= 1`).

**9. Slurry friction increment**

The empirical friction form implemented for each regime is:

\[
f_m-f_w=\Delta f=
K\,C_{\%}^{\alpha}\,f_w^{\beta}\,
C_D^{\gamma}\left(\frac{1}{Fr}\right)^{\delta}
\]

\[
f_m=f_w+\Delta f
\]

The coefficient sets are:

| Regime | `K` | `α` | `β` | `γ` | `δ` |
|---|---:|---:|---:|---:|---:|
| 0 — stationary bed | 0.4036 | 0.7389 | 0.7717 | −0.4054 | −1.096 |
| 1 — saltation | 0.9857 | 1.0180 | 1.0460 | −0.4213 | −1.354 |
| 2 — heterogeneous | 0.5513 | 0.8687 | 1.2000 | −0.1677 | −0.6938 |
| 3 — homogeneous | 0.8444 | 0.5024 | 1.4280 | 0.1516 | −0.3531 |

`f_w` and `f_m` are Fanning factors. The corresponding Darcy factor is four times the Fanning factor.

### Module 3 — Pressure drop and power

**10. Pressure gradient**

The Turian–Yuan friction convention used in the project scheme is normalized by **water density**:

\[
\frac{\Delta p}{L}=\frac{2f_m\rho_w v^2}{D}
\]

**11. Total pressure drop**

\[
\Delta p=\left(\frac{\Delta p}{L}\right)L
\]

**12. Hydraulic power and pump shaft power**

The total mixture flow through all parallel pipes is used:

\[
W_h=\Delta p\,Q_m
\]

\[
W=\frac{W_h}{\eta}
\]

Parallel pipes have the same pressure drop (for equal lengths and endpoints); their flow rates add. Do not multiply the total pressure drop by the number of pipes.

**13. Specific energy**

The code reports energy per transported sand mass and pipeline distance:

\[
e=\frac{W}{G_s L}
\quad\left[\frac{\mathrm{J}}{\mathrm{kg\,m}}\right]
\]

Conversion used in the code:

\[
e_{\mathrm{kWh/(t\,km)}}=\frac{e_{\mathrm{J/(kg\,m)}}}{3.6}
\]

**14. Indicative pumping-station count**

\[
N_{st}=\left\lceil
\frac{\Delta p\;[\mathrm{bar}]}{p_{max}\;[\mathrm{bar/station}]}
\right\rceil
\]

The code assumes `p_max = 100 bar` per station. This is only a simple screening estimate; actual station spacing requires equipment, pressure-rating, elevation, transient, and hydraulic design checks.

### Module 4 — Settling, mixing, and concentration profile

**15. Particle Reynolds number and Richardson–Zaki exponent**

The code iterates the following pair of relations, starting with `v_t = v_∞`:

\[
Re_p=\frac{v_t d}{\nu}
\]

\[
n=4.45\,Re_p^{-0.1}
\]

**16. Hindered settling velocity**

\[
v_t=v_\infty(1-C)^n
\]

The iteration stops when the change in `v_t` is below `10^{-12}` m/s or the iteration limit is reached.

**17. Wall shear stress and friction velocity**

\[
\tau_w=\frac{f_m\rho_w v^2}{2}
\]

\[
u_* = \sqrt{\frac{\tau_w}{\rho_w}}
       =v\sqrt{\frac{f_m}{2}}
\]

**18. Turbulent particle diffusivity**

The project specifies `ζ = 0.1`:

\[
\epsilon_s=\zeta u_*D
\]

**19. Settling-to-mixing parameter**

\[
P=\frac{v_tD}{\epsilon_s}
=\frac{v_t}{\zeta u_*}
\]

**20. Logistic vertical concentration profile**

For constant particle diffusivity and constant hindered settling velocity, the profile implemented is:

\[
c(y)=\frac{1}{1+B\exp\left(P\frac{y}{D}\right)},
\qquad 0\le y\le D
\]

`y = 0` is the pipe bottom and `y = D` is the top. `B` is not assigned arbitrarily: it is found numerically so that the area-averaged concentration equals the prescribed mean `C`.

**21. Circular-pipe area weighting and mean-concentration condition**

At height `y`, the horizontal chord width of a circular pipe is:

\[
w(y)=2\sqrt{R_p^2-(y-R_p)^2},
\qquad R_p=\frac{D}{2}
\]

The cross-sectional area is:

\[
A_p=\frac{\pi D^2}{4}
=\int_0^D w(y)\,dy
\]

The area-average constraint is:

\[
C=\frac{1}{A_p}\int_0^D c(y)w(y)\,dy
\]

The code evaluates this integral numerically using the trapezoidal rule with 501 height points and finds `B` by bisection on `ln(B)`. It then reports bottom concentration `c(0)`, top concentration `c(D)`, and the numerical area average.

### Module 5 — Deposition criteria and optimization

**22. Turian–Yuan critical velocity**

The project calculation scheme describes the stricter TY no-deposition boundary as the saltation-to-heterogeneous transition:

\[
R_{12}(v_c^{TY})=1
\]

The code solves this equation for velocity by bisection. This is a selected design criterion; the project scheme also notes that `R01 = 1` could be used for the less restrictive stationary-bed boundary.

**23. Durand critical velocity**

\[
v_c^{D}=F_L\sqrt{2gD(s-1)}
\]

The code uses the assumed `F_L = 1.20`.

**24. Wasp critical velocity**

\[
v_c^{W}=4\left(\frac{d}{D}\right)^{1/6}
C^{1/5}\sqrt{2gD(s-1)}
\]

Here `C` is a volume fraction, not a percentage.

**25. Controlling critical velocity and safety factor**

\[
v_c=\max\left(v_c^{TY},v_c^{D},v_c^{W}\right)
\]

\[
v_{required}=k_s v_c,
\qquad k_s=1.10
\]

A design passes the deposition screen if:

\[
v\ge v_{required}
\]

The displayed actual-to-required margin is:

\[
M=\frac{v}{k_s v_c}
\]

`M ≥ 1` means the design passes the coded screen. A value very close to 1 indicates little margin for uncertainty.

**26. Search grid and feasible designs**

The program evaluates:

\[
D=0.020,0.025,\ldots,0.300\;\mathrm{m}
\]

\[
N=1,2,\ldots,20
\]

\[
C=0.010,0.015,\ldots,0.400
\]

The total number of candidate designs is the product of the number of values in these three grids. A design is retained only if it meets the velocity safety constraint, the pipe and concentration bounds, and the stated Turian–Yuan data filters (`v ≤ 6.7 m/s`, `C ≤ 42 vol%`). The diameter grid (0.02–0.30 m) is also within the 1.3–70 cm diameter range stated in the project calculation scheme.

For computational efficiency, the optimizer tests the TY condition at `v/k_s` instead of solving a separate bisection for every grid point. This is equivalent to the chosen TY condition when the transition number increases monotonically with velocity over the evaluated interval.

**27. Optimization objectives**

Part A minimizes water flow:

\[
\min Q_w
\]

Since `Q_w = Q_s(1-C)/C` and `Q_s` is fixed, this is equivalent to maximizing `C` over the feasible grid. Among designs with the same maximum concentration, the code selects the one with the lowest shaft power (then fewer pipes).

Part B minimizes pump shaft power:

\[
\min W
\]

Ties are resolved by selecting fewer pipes and then lower water flow.

This is a finite grid search, not a continuous global optimization. The selected result can change if the grid step, bounds, safety factor, or empirical coefficients change.

---

## 5. How to run the program

### Google Colab

1. Open a new notebook at [Google Colab](https://colab.research.google.com/).
2. Upload `sand_hydraulic_transport_final.py` using the Files panel.
3. Run the script in a code cell:

```python
!python /content/sand_hydraulic_transport_final.py
```

If you instead paste the full Python script into a notebook cell, run that cell directly. The required libraries are NumPy and Matplotlib; Colab normally includes both.

### Local computer

Install dependencies if they are not already installed:

```bash
python -m pip install numpy matplotlib
```

Then run:

```bash
python sand_hydraulic_transport_final.py
```

The program prints the baseline check, both optimized designs, deposition checks, concentration-profile checks, and a comparison table. It then opens the four plots. In a headless environment, save figures to files rather than relying on `plt.show()`.

## 6. Understanding the plots

1. **Feasible Design Map — Water Consumption:** colors show water flow for feasible `(D, C)` combinations. The Part A star marks the minimum-water design found by the grid search.
2. **Feasible Design Map — Pumping Power:** colors show shaft power for feasible combinations. The Part B star marks the minimum-power design.
3. **Pressure Gradient vs Velocity:** compares the modeled slurry pressure gradient with pure water at the Part B diameter and concentration. The operating velocity is marked.
4. **Vertical Solids Concentration Profiles:** shows local concentration from pipe bottom (`y/D = 0`) to top (`y/D = 1`) for Part A and Part B. Dashed vertical lines show the respective mean concentrations.

The two maps show feasible grid points only. They are not continuous contour solutions and should be interpreted at the grid resolution used.

---

## 7. Interpreting the model results

- A higher mean solids concentration reduces the water needed to carry a fixed sand volumetric flow rate.
- Raising concentration also changes the Turian–Yuan regime numbers, slurry friction, settling velocity, and deposition criteria.
- Smaller pipe diameter can increase velocity for a fixed flow but can also increase frictional pressure loss.
- Part A and Part B need not select the same design because minimum water and minimum pumping power are different objectives.
- The concentration profile is calculated after optimization for each selected design. It does **not** feed back into the friction-factor calculation or optimization loop in this version.
- A bottom concentration below 60% is only a screening check, not proof that deposition cannot occur. The deposition criteria in Module 5 must also be considered.

---

## 8. Important limitations and checks before engineering use

This is an academic calculation model, not a certified pipeline design package. The following points must be stated and checked in any presentation or report:

1. **Empirical correlations:** Turian–Yuan correlations are empirical and have scatter. Their coefficients, units, regime logic, and applicable ranges should be compared with the original 1977 paper. The project calculation scheme reports substantially larger errors for bed regimes than for suspended regimes.
2. **Particle data:** `C_D = 8.7` and `v_∞ = 0.022 m/s` are reference-table values for 200 μm particles. The current script does not independently reproduce the paper's particle-property equations (37–38).
3. **Durand factor:** `F_L = 1.20` is an assumption. Its suitability depends on the particle size, pipe, concentration, and the chart/correlation being used. Perform a sensitivity check over a defensible range.
4. **TY deposition boundary:** The code uses `R12 = 1` as the TY critical boundary. The project scheme explicitly distinguishes this stricter criterion from `R01 = 1`, which only marks the stationary-bed-to-saltation boundary. Explain this choice.
5. **Safety margin:** The code uses `k_s = 1.10`. A design that only just passes this limit is sensitive to correlation error and input uncertainty. Consider a more conservative margin and rerun the search.
6. **Part A concentration limit:** If the optimum is at `C_MAX = 0.40`, the result is constrained by the assumed upper bound. It does not prove that 40% is the unconstrained physical optimum.
7. **Pressure and power:** The code uses the Turian–Yuan Fanning-factor convention with water density: `dp/dL = 2 f_m ρ_w v²/D`. Do not replace water density with mixture density unless the chosen correlation is reformulated consistently.
8. **Pumping stations:** The station count assumes a simple maximum pressure drop per station. It is not a station-layout or pump-selection calculation.
9. **Simplifications:** The current model assumes steady flow, identical parallel pipes, equal flow split, horizontal route, no elevation changes, and no minor losses. It does not size pumps, check transient pressure, model wear, or account for particle-size distribution.
10. **Optimization resolution:** The design is selected from a discrete grid. Refine `D_STEP` and `C_STEP` and confirm that the result is stable before presenting the optimum as robust.
11. **Module 4 closure:** The vertical concentration profile uses constant diffusivity and constant hindered settling velocity based on the mean concentration. It is a simplified profile model and does not alter the pressure-drop or optimization calculation.
12. **No independent analytical validation implied:** Successful execution and a normalized area-average concentration do not independently validate the empirical correlations. Perform at least one hand calculation and a sensitivity analysis.

### Recommended validation checklist

- [ ] Independently calculate `G_s`, `Q_s`, `Q_w`, `Q_m`, and baseline velocity.
- [ ] Confirm the Fanning/Darcy conversion (`λ = 4f`) is applied consistently.
- [ ] Check the six TY regime numbers against the paper's coefficient table.
- [ ] Confirm the selected regime is consistent with the signs of `R01−1`, `R12−1`, and `R23−1` and the additional transition checks.
- [ ] Verify the pressure-gradient convention and use total mixture flow for pump power.
- [ ] Compare the three critical-velocity estimates and identify the controlling one.
- [ ] Verify the selected design has `v/(k_s v_c) ≥ 1`.
- [ ] Check that the area-average concentration equals the input mean concentration within numerical tolerance.
- [ ] Refine the optimization grid and compare the selected designs.
- [ ] Test sensitivity to `F_L`, `k_s`, roughness, pump efficiency, and `ζ`.
- [ ] Clearly label all assumptions in the submitted report.

---

## 9. Main parameters to change

All project settings are grouped near the top of `sand_hydraulic_transport_final.py` under **“PROJECT INPUTS AND EXPLICIT ASSUMPTIONS”**. For the requested project variant, retain:

```python
SAND_RATE_TPH = 50.0
PIPELINE_LENGTH_KM = 100.0
PARTICLE_DIAMETER_UM = 200.0
EDDY_COEFFICIENT = 0.10
```

The optimization search controls are also in that section (`D_MIN`, `D_MAX`, `D_STEP`, `C_MIN`, `C_MAX`, `C_STEP`, `N_MIN`, `N_MAX`). Change assumptions one at a time and record the effect on both optimum designs.

---

## 10. References

1. Turian, R. M., and Yuan, T.-F. (1977). **Flow of Slurries in Pipelines.** *AIChE Journal*, 23(3), 232–243. The project uses the paper's flow-regime delineation and slurry-friction correlations.
2. **Project 2 — Sand Hydraulic Transport Model: Complete Calculation Scheme** (provided project calculation document, 4 December 2026). Used for the selected project variant, assumptions, optimization approach, deposition checks, concentration-profile workflow, and reporting checklist.
3. Course Lecture 8 material on particle settling and particle diffusion, as referenced by the project calculation scheme. Consult the instructor-provided lecture slides for the exact course formulation.

**Source distinction:** Project-given values and Turian–Yuan coefficients are distinguished above from additional modeling assumptions (for example, sand density, roughness, pump efficiency, `F_L`, concentration cap, and safety factor). Do not present the latter as values specified by the assignment.
