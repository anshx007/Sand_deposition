# ============================================================
# SAND HYDRAULIC TRANSPORT MODEL
# Modules 1-5 | Project 2 | Single integrated Python script
# Uses the non-parenthesized project variant:
# 50 t/h sand, 100 km pipeline, 200 micrometre particles.
#
# Libraries: numpy, matplotlib
# In Google Colab, these are normally preinstalled.
# ============================================================

import math
import numpy as np
import matplotlib.pyplot as plt

# ============================================================
# 1. PROJECT INPUTS AND EXPLICIT ASSUMPTIONS
# ============================================================

SAND_RATE_TPH = 50.0
PIPELINE_LENGTH_KM = 100.0
PARTICLE_DIAMETER_UM = 200.0

SAND_DENSITY = 2650.0          # kg/m3, quartz
WATER_DENSITY = 998.0          # kg/m3, water at 20 C
WATER_VISCOSITY = 1.0e-3       # Pa.s
GRAVITY = 9.81                 # m/s2

PIPE_ROUGHNESS = 45.0e-6       # m, steel pipe
PUMP_EFFICIENCY = 0.70
EDDY_COEFFICIENT = 0.10        # zeta, from project statement

# Optimization bounds from the project calculation scheme
D_MIN = 0.020                  # m
D_MAX = 0.300                  # m
D_STEP = 0.005                 # m
C_MIN = 0.010                  # volume fraction
C_MAX = 0.400                  # volume fraction (assumed upper limit)
C_STEP = 0.005
N_MIN = 1
N_MAX = 20

# Safety and deposition assumptions
VELOCITY_SAFETY_FACTOR = 1.10
DURAND_FL = 1.20               # assumed chart value for 0.2 mm sand
TY_MAX_VELOCITY = 6.7          # m/s, upper Turian-Yuan data range
TY_MAX_CONCENTRATION_PERCENT = 42.0

# Optional pumping-station estimate
MAX_PRESSURE_PER_STATION_BAR = 100.0

# Water kinematic viscosity
WATER_KINEMATIC_VISCOSITY = WATER_VISCOSITY / WATER_DENSITY

# Particle reference properties from the project calculation scheme,
# Table in Step 3 (Turian-Yuan particle-property reference values).
# Values are not silently extrapolated to other particle sizes.
PARTICLE_REFERENCE = {
    200.0: {
        "karman_number": 13.1,
        "free_particle_reynolds": 4.5,
        "drag_coefficient": 8.7,
        "free_settling_velocity": 0.0220
    },
    250.0: {
        "karman_number": 18.4,
        "free_particle_reynolds": 7.7,
        "drag_coefficient": 5.7,
        "free_settling_velocity": 0.0310
    }
}

if PARTICLE_DIAMETER_UM not in PARTICLE_REFERENCE:
    raise ValueError(
        "No validated particle reference values are provided for this "
        "diameter. Add the Turian-Yuan Eq. 37-38 calculation before "
        "changing PARTICLE_DIAMETER_UM."
    )

PARTICLE = PARTICLE_REFERENCE[PARTICLE_DIAMETER_UM]
PARTICLE_DIAMETER = PARTICLE_DIAMETER_UM * 1.0e-6
DRAG_COEFFICIENT = PARTICLE["drag_coefficient"]
FREE_SETTLING_VELOCITY = PARTICLE["free_settling_velocity"]

SAND_MASS_FLOW = SAND_RATE_TPH * 1000.0 / 3600.0
SAND_VOLUME_FLOW = SAND_MASS_FLOW / SAND_DENSITY
PIPELINE_LENGTH = PIPELINE_LENGTH_KM * 1000.0
RELATIVE_DENSITY = SAND_DENSITY / WATER_DENSITY

# ============================================================
# 2. TURian-YUAN CORRELATION COEFFICIENTS
# Concentration C is entered in volume percent in these equations.
# ============================================================

TRANSITION_COEFFICIENTS = {
    "R01": (31.93, 1.083, 1.064, -0.0616),
    "R12": (2.411, 0.2263, -0.2334, -0.3840),
    "R23": (0.2859, 1.075, -0.6700, -0.9375),
    "R13": (1.167, 0.5153, -0.3820, -0.5724),
    "R02": (0.4608, -0.3225, -1.065, -0.5906),
    "R03": (0.3703, 0.3183, -0.8837, -0.7496)
}

SLURRY_FRICTION_COEFFICIENTS = {
    0: (0.4036, 0.7389, 0.7717, -0.4054, -1.096),
    1: (0.9857, 1.0180, 1.0460, -0.4213, -1.354),
    2: (0.5513, 0.8687, 1.2000, -0.1677, -0.6938),
    3: (0.8444, 0.5024, 1.4280,  0.1516, -0.3531)
}

REGIME_NAMES = {
    0: "Stationary bed",
    1: "Saltation",
    2: "Heterogeneous suspension",
    3: "Homogeneous suspension"
}

# ============================================================
# 3. MODULE 1 - FLOW RATES AND HYDRAULICS
# ============================================================

def calculate_flow_rates(concentration):
    """C is a volume fraction, not percent."""
    if not 0.0 < concentration < 1.0:
        raise ValueError("Solids concentration must be between 0 and 1.")

    q_s = SAND_VOLUME_FLOW
    q_w = q_s * (1.0 - concentration) / concentration
    q_m = q_s / concentration
    return q_s, q_w, q_m

def calculate_velocity(total_mixture_flow, diameter, number_of_pipes):
    """Parallel pipes share total flow equally."""
    area = math.pi * diameter**2 / 4.0
    flow_per_pipe = total_mixture_flow / number_of_pipes
    return flow_per_pipe / area

def calculate_reynolds(velocity, diameter):
    return WATER_DENSITY * velocity * diameter / WATER_VISCOSITY

def calculate_water_fanning_factor(velocity, diameter):
    """
    Haaland explicit approximation for Darcy friction factor,
    converted to Fanning: f_w = lambda_Darcy / 4.
    Laminar Fanning factor = 16/Re.
    """
    reynolds = calculate_reynolds(velocity, diameter)

    if reynolds <= 0.0:
        raise ValueError("Reynolds number must be positive.")

    if reynolds < 2300.0:
        return 16.0 / reynolds

    relative_roughness = PIPE_ROUGHNESS / diameter
    inv_sqrt_darcy = -1.8 * math.log10(
        (relative_roughness / 3.7)**1.11 + 6.9 / reynolds
    )
    darcy_factor = 1.0 / inv_sqrt_darcy**2
    return darcy_factor / 4.0

# ============================================================
# 4. MODULE 2 - TURIAN-YUAN FLOW REGIME AND SLURRY FRICTION
# ============================================================

def calculate_froude(velocity, diameter):
    return velocity**2 / (
        diameter * GRAVITY * (RELATIVE_DENSITY - 1.0)
    )

def calculate_transition_numbers(velocity, diameter, concentration, fw):
    """
    Turian-Yuan regime numbers.
    The empirical correlations require concentration in volume percent.
    """
    c_percent = concentration * 100.0
    froude = calculate_froude(velocity, diameter)
    results = {}

    for name, (k, alpha, beta, gamma) in TRANSITION_COEFFICIENTS.items():
        results[name] = (
            k * c_percent**alpha * fw**beta
            * DRAG_COEFFICIENT**gamma * froude
        )

    return results

def identify_flow_regime(regime_numbers):
    """
    Table 6 / regime-selection logic:
    first inspect signs of R01-1, R12-1 and R23-1;
    use R03, R02 or R13 for anomalous configurations.
    """
    signs = (
        regime_numbers["R01"] >= 1.0,
        regime_numbers["R12"] >= 1.0,
        regime_numbers["R23"] >= 1.0
    )

    if signs == (False, False, False):
        return 0
    if signs == (True, False, False):
        return 1
    if signs == (True, True, False):
        return 2
    if signs == (True, True, True):
        return 3

    if signs in ((False, False, True), (False, True, True)):
        return 0 if regime_numbers["R03"] < 1.0 else 3

    if signs == (False, True, False):
        return 0 if regime_numbers["R02"] < 1.0 else 2

    if signs == (True, False, True):
        return 1 if regime_numbers["R13"] < 1.0 else 3

    raise ValueError(f"Unclassified Turian-Yuan configuration: {signs}")

def calculate_slurry_fanning_factor(regime, velocity, diameter,
                                    concentration, fw):
    """
    Turian-Yuan friction increment:
    f - fw = K C^alpha fw^beta CD^gamma
              [D g (s-1) / v^2]^delta

    Here C is volume percent and the bracket is 1/Fr.
    """
    c_percent = concentration * 100.0
    froude = calculate_froude(velocity, diameter)

    k, alpha, beta, gamma, delta = SLURRY_FRICTION_COEFFICIENTS[regime]

    friction_increment = (
        k * c_percent**alpha * fw**beta
        * DRAG_COEFFICIENT**gamma
        * (1.0 / froude)**delta
    )

    fm = fw + friction_increment
    return friction_increment, fm

def calculate_hydraulic_state(diameter, number_of_pipes, concentration):
    q_s, q_w, q_m = calculate_flow_rates(concentration)
    velocity = calculate_velocity(q_m, diameter, number_of_pipes)
    reynolds = calculate_reynolds(velocity, diameter)
    fw = calculate_water_fanning_factor(velocity, diameter)
    froude = calculate_froude(velocity, diameter)

    r_numbers = calculate_transition_numbers(
        velocity, diameter, concentration, fw
    )
    regime = identify_flow_regime(r_numbers)

    delta_f, fm = calculate_slurry_fanning_factor(
        regime, velocity, diameter, concentration, fw
    )

    return {
        "q_s": q_s,
        "q_w": q_w,
        "q_m": q_m,
        "velocity": velocity,
        "reynolds": reynolds,
        "fw": fw,
        "froude": froude,
        "r_numbers": r_numbers,
        "regime": regime,
        "delta_f": delta_f,
        "fm": fm
    }

# ============================================================
# 5. MODULE 3 - PRESSURE DROP, POWER AND SPECIFIC ENERGY
# ============================================================

def calculate_pressure_and_power(diameter, state):
    """
    Turian-Yuan Fanning definition is normalized by water density:
    dp/dL = 2 f_m rho_water v^2 / D.
    For parallel pipes, total pump flow is the sum of pipe flows.
    """
    velocity = state["velocity"]
    total_flow = state["q_m"]
    fm = state["fm"]

    pressure_gradient = (
        2.0 * fm * WATER_DENSITY * velocity**2 / diameter
    )
    pressure_drop = pressure_gradient * PIPELINE_LENGTH
    hydraulic_power = pressure_drop * total_flow
    shaft_power = hydraulic_power / PUMP_EFFICIENCY

    specific_energy_j_kg_m = (
        shaft_power / (SAND_MASS_FLOW * PIPELINE_LENGTH)
    )
    specific_energy_kwh_t_km = specific_energy_j_kg_m * (1.0 / 3.6)

    stations = math.ceil(
        (pressure_drop / 1.0e5) / MAX_PRESSURE_PER_STATION_BAR
    )

    return {
        "pressure_gradient": pressure_gradient,
        "pressure_drop": pressure_drop,
        "hydraulic_power": hydraulic_power,
        "shaft_power": shaft_power,
        "specific_energy": specific_energy_kwh_t_km,
        "stations": stations
    }

# ============================================================
# 6. MODULE 4 - SETTLING, TURBULENT MIXING AND CONCENTRATION PROFILE
# ============================================================

def calculate_hindered_settling_velocity(mean_concentration):
    """
    Richardson-Zaki hindered settling:
        vt = v_inf (1-C)^n
    Iterative exponent used in the project calculation scheme:
        n = 4.45 Re_p^(-0.1)
        Re_p = vt*d/nu
    """
    vt = FREE_SETTLING_VELOCITY

    for _ in range(500):
        rep = max(vt * PARTICLE_DIAMETER / WATER_KINEMATIC_VISCOSITY, 1e-12)
        exponent = 4.45 * rep**(-0.1)
        vt_new = FREE_SETTLING_VELOCITY * (
            1.0 - mean_concentration
        )**exponent

        if abs(vt_new - vt) < 1e-12:
            vt = vt_new
            break
        vt = vt_new

    rep = vt * PARTICLE_DIAMETER / WATER_KINEMATIC_VISCOSITY
    exponent = 4.45 * rep**(-0.1)
    return vt, rep, exponent

def calculate_concentration_profile(diameter, concentration, state):
    """
    Constant particle diffusivity and constant hindered settling velocity.

    From the project statement:
        epsilon_s = zeta * u_star * D
        u_star = v * sqrt(f_m/2)
        P = vt*D/epsilon_s

    Zero net vertical particle flux gives a logistic profile:
        c(y) = 1 / [1 + B exp(P*y/D)]

    B is found so that the area-weighted average over the circular
    pipe cross-section equals the specified mean concentration.
    """
    velocity = state["velocity"]
    fm = state["fm"]

    wall_shear = fm * WATER_DENSITY * velocity**2 / 2.0
    friction_velocity = math.sqrt(wall_shear / WATER_DENSITY)
    diffusivity = EDDY_COEFFICIENT * friction_velocity * diameter

    vt, rep, rz_exponent = calculate_hindered_settling_velocity(
        concentration
    )

    settling_mixing_parameter = vt * diameter / diffusivity

    # Height from pipe bottom to top
    y = np.linspace(0.0, diameter, 501)
    radius = diameter / 2.0

    # Chord width at each height; area integral equals pi*D^2/4
    chord = 2.0 * np.sqrt(
        np.maximum(radius**2 - (y - radius)**2, 0.0)
    )
    area = np.trapezoid(chord, y)

    def profile_for_logB(log_b):
        b = math.exp(log_b)
        return 1.0 / (
            1.0 + b * np.exp(settling_mixing_parameter * y / diameter)
        )

    def area_average(log_b):
        c_y = profile_for_logB(log_b)
        return np.trapezoid(c_y * chord, y) / area

    # Average concentration decreases monotonically as B increases.
    lo, hi = -30.0, 30.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if area_average(mid) > concentration:
            lo = mid
        else:
            hi = mid

    log_b = 0.5 * (lo + hi)
    b = math.exp(log_b)
    c_y = profile_for_logB(log_b)
    average_check = np.trapezoid(c_y * chord, y) / area

    return {
        "y": y,
        "y_over_D": y / diameter,
        "concentration_profile": c_y,
        "free_settling_velocity": FREE_SETTLING_VELOCITY,
        "hindered_settling_velocity": vt,
        "particle_reynolds": rep,
        "richardson_zaki_exponent": rz_exponent,
        "wall_shear_stress": wall_shear,
        "friction_velocity": friction_velocity,
        "eddy_diffusivity": diffusivity,
        "settling_mixing_parameter": settling_mixing_parameter,
        "B": b,
        "bottom_concentration": c_y[0],
        "top_concentration": c_y[-1],
        "area_average": average_check
    }

# ============================================================
# 7. MODULE 5 - DEPOSITION VELOCITIES AND DESIGN OPTIMIZATION
# ============================================================

def calculate_ty_critical_velocity(diameter, concentration):
    """
    TY deposition boundary selected for this project:
    R12 = 1 (saltation -> heterogeneous transition).
    The critical velocity is solved by bisection.
    """
    def residual(velocity):
        fw = calculate_water_fanning_factor(velocity, diameter)
        r = calculate_transition_numbers(
            velocity, diameter, concentration, fw
        )
        return r["R12"] - 1.0

    lo, hi = 1e-4, 20.0

    if residual(lo) >= 0.0:
        return lo
    if residual(hi) <= 0.0:
        return hi

    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if residual(mid) >= 0.0:
            hi = mid
        else:
            lo = mid

    return 0.5 * (lo + hi)

def calculate_deposition_velocities(diameter, concentration):
    """
    Three checks specified in the project calculation scheme:
      1. Turian-Yuan: R12 = 1
      2. Durand: v_c = FL sqrt(2 g D (s-1))
      3. Wasp: v_c = 4 (d/D)^(1/6) C^(1/5)
                    sqrt(2 g D (s-1))
    The strictest (largest) critical velocity controls.
    """
    base_velocity = math.sqrt(
        2.0 * GRAVITY * diameter * (RELATIVE_DENSITY - 1.0)
    )

    v_ty = calculate_ty_critical_velocity(diameter, concentration)
    v_durand = DURAND_FL * base_velocity
    v_wasp = (
        4.0
        * (PARTICLE_DIAMETER / diameter)**(1.0 / 6.0)
        * concentration**(1.0 / 5.0)
        * base_velocity
    )

    controlling = max(v_ty, v_durand, v_wasp)

    return {
        "v_ty": v_ty,
        "v_durand": v_durand,
        "v_wasp": v_wasp,
        "v_critical": controlling
    }

def optimize_designs():
    """
    Grid search:
      D = 0.02 to 0.30 m in 0.005 m steps
      N = 1 to 20 parallel pipes
      C = 0.01 to 0.40 in 0.005 steps

    Feasibility:
      - actual velocity >= 1.10 * each critical velocity
      - within the Turian-Yuan data limits:
        velocity <= 6.7 m/s, C <= 42 vol%
      - D within project limits

    Part A: maximize C (minimum water); tie-break with minimum power.
    Part B: minimize shaft power; tie-break with smaller N, then water.
    """
    diameters = np.round(
        np.arange(D_MIN, D_MAX + 0.5 * D_STEP, D_STEP), 6
    )
    concentrations = np.round(
        np.arange(C_MIN, C_MAX + 0.5 * C_STEP, C_STEP), 6
    )

    total_candidates = (
        len(diameters) * N_MAX * len(concentrations)
    )

    feasible = []

    for diameter in diameters:
        for number_of_pipes in range(N_MIN, N_MAX + 1):
            for concentration in concentrations:

                state = calculate_hydraulic_state(
                    diameter, number_of_pipes, concentration
                )
                velocity = state["velocity"]

                # Turian-Yuan published data-range filter.
                if velocity > TY_MAX_VELOCITY:
                    continue
                if concentration * 100.0 > TY_MAX_CONCENTRATION_PERCENT:
                    continue

                # Calculate Durand and Wasp explicitly.
                base_velocity = math.sqrt(
                    2.0 * GRAVITY * diameter
                    * (RELATIVE_DENSITY - 1.0)
                )
                v_durand = DURAND_FL * base_velocity
                v_wasp = (
                    4.0
                    * (PARTICLE_DIAMETER / diameter)**(1.0 / 6.0)
                    * concentration**(1.0 / 5.0)
                    * base_velocity
                )

                # Avoid solving a bisection for every grid point:
                # v >= ks*v_TY is equivalent to R12(v/ks) >= 1
                # for the monotonic transition relation.
                fw_at_safety_velocity = calculate_water_fanning_factor(
                    velocity / VELOCITY_SAFETY_FACTOR, diameter
                )
                r_at_safety_velocity = calculate_transition_numbers(
                    velocity / VELOCITY_SAFETY_FACTOR,
                    diameter,
                    concentration,
                    fw_at_safety_velocity
                )
                ty_feasible = r_at_safety_velocity["R12"] >= 1.0

                controlling_non_ty = max(v_durand, v_wasp)
                non_ty_feasible = (
                    velocity >= VELOCITY_SAFETY_FACTOR * controlling_non_ty
                )

                if not (ty_feasible and non_ty_feasible):
                    continue

                power = calculate_pressure_and_power(
                    diameter, state
                )

                feasible.append({
                    "diameter": float(diameter),
                    "number_of_pipes": int(number_of_pipes),
                    "concentration": float(concentration),
                    "state": state,
                    "power": power,
                    "water_flow": state["q_w"],
                    "velocity": velocity,
                    "v_durand": v_durand,
                    "v_wasp": v_wasp
                })

    if not feasible:
        raise RuntimeError(
            "No feasible designs found. Recheck constraints and assumptions."
        )

    # Part A: minimum water = maximum C.
    # Among equal C designs, choose minimum shaft power.
    max_concentration = max(x["concentration"] for x in feasible)
    part_a_candidates = [
        x for x in feasible
        if abs(x["concentration"] - max_concentration) < 1e-10
    ]
    part_a = min(
        part_a_candidates,
        key=lambda x: (
            x["power"]["shaft_power"],
            x["number_of_pipes"]
        )
    )

    # Part B: minimum shaft power; tie-break smaller N, then lower water flow.
    part_b = min(
        feasible,
        key=lambda x: (
            x["power"]["shaft_power"],
            x["number_of_pipes"],
            x["water_flow"]
        )
    )

    return {
        "total_candidates": total_candidates,
        "feasible_count": len(feasible),
        "feasible": feasible,
        "part_a": part_a,
        "part_b": part_b,
        "diameters": diameters,
        "concentrations": concentrations
    }

# ============================================================
# 8. REPORTING
# ============================================================

def print_module4(design, label):
    state = design["state"]
    profile = calculate_concentration_profile(
        design["diameter"], design["concentration"], state
    )

    print(f"\nMODULE 4 - CONCENTRATION PROFILE ({label})")
    print("-" * 75)
    print(f"Free settling velocity      : {profile['free_settling_velocity']:.6f} m/s")
    print(f"Hindered settling velocity  : {profile['hindered_settling_velocity']:.6f} m/s")
    print(f"Particle Reynolds number    : {profile['particle_reynolds']:.6f}")
    print(f"Richardson-Zaki exponent   : {profile['richardson_zaki_exponent']:.6f}")
    print(f"Wall shear stress          : {profile['wall_shear_stress']:.5f} Pa")
    print(f"Friction velocity          : {profile['friction_velocity']:.6f} m/s")
    print(f"Eddy diffusivity           : {profile['eddy_diffusivity']:.8f} m2/s")
    print(f"Settling/mixing parameter P: {profile['settling_mixing_parameter']:.6f}")
    print(f"Logistic constant B        : {profile['B']:.8f}")
    print(f"Bottom concentration       : {profile['bottom_concentration']*100:.4f} %")
    print(f"Top concentration          : {profile['top_concentration']*100:.4f} %")
    print(f"Area-average concentration : {profile['area_average']*100:.6f} %")

    if profile["bottom_concentration"] >= 0.60:
        print("WARNING: Bottom concentration approaches/exceeds close packing.")
    else:
        print("Bottom concentration is below the approximate 60% close-packing check.")

    return profile

def print_design(design, label):
    diameter = design["diameter"]
    number_of_pipes = design["number_of_pipes"]
    concentration = design["concentration"]
    state = design["state"]
    power = design["power"]

    deposition = calculate_deposition_velocities(
        diameter, concentration
    )

    required_velocity = (
        VELOCITY_SAFETY_FACTOR * deposition["v_critical"]
    )
    velocity_margin = state["velocity"] / required_velocity

    print("\n" + "=" * 75)
    print(label)
    print("=" * 75)
    print(f"Pipe diameter            : {diameter:.4f} m")
    print(f"Number of pipes          : {number_of_pipes:d}")
    print(f"Solids concentration     : {concentration*100:.3f} %")
    print(f"Mixture velocity         : {state['velocity']:.5f} m/s")
    print(f"Water flow               : {state['q_w']*3600:.4f} m3/hour")
    print(f"Total mixture flow       : {state['q_m']:.8f} m3/s")
    print(f"Flow per pipe            : {state['q_m']/number_of_pipes:.8f} m3/s")
    print(f"Flow regime              : {REGIME_NAMES[state['regime']]}")
    print(f"Reynolds number          : {state['reynolds']:.2f}")
    print(f"Froude number            : {state['froude']:.6f}")
    print(f"Water Fanning factor     : {state['fw']:.8f}")
    print(f"Slurry Fanning factor    : {state['fm']:.8f}")
    print(f"Pressure gradient        : {power['pressure_gradient']/1000:.5f} kPa/m")
    print(f"Pressure drop            : {power['pressure_drop']/1e6:.5f} MPa")
    print(f"Pressure drop            : {power['pressure_drop']/1e5:.3f} bar")
    print(f"Hydraulic power          : {power['hydraulic_power']/1e6:.5f} MW")
    print(f"Pump shaft power         : {power['shaft_power']/1e6:.5f} MW")
    print(f"Specific energy          : {power['specific_energy']:.5f} kWh/(t.km)")
    print(f"Estimated pump stations  : {power['stations']:d}")

    print("\nDEPOSITION CHECK")
    print("-" * 75)
    print(f"TY critical velocity     : {deposition['v_ty']:.5f} m/s")
    print(f"Durand velocity          : {deposition['v_durand']:.5f} m/s")
    print(f"Wasp velocity            : {deposition['v_wasp']:.5f} m/s")
    print(f"Controlling velocity     : {deposition['v_critical']:.5f} m/s")
    print(f"Required velocity (x{VELOCITY_SAFETY_FACTOR:.2f}) : {required_velocity:.5f} m/s")
    print(f"Actual/required margin   : {velocity_margin:.5f}")

    if velocity_margin >= 1.0:
        print("Deposition constraint    : PASS")
    else:
        print("Deposition constraint    : FAIL")

    if state["velocity"] > TY_MAX_VELOCITY:
        print("Correlation range        : EXTRAPOLATION (velocity above 6.7 m/s)")
    else:
        print("Correlation range        : within stated velocity range")

    print("\nTURIAN-YUAN REGIME NUMBERS")
    for name, value in state["r_numbers"].items():
        print(f"{name:<8}: {value:.6f}")

    return deposition

def print_comparison(part_a, part_b):
    def row(label, a, b, unit=""):
        print(f"{label:<34} {a:>15.5f} {b:>15.5f} {unit}")

    print("\n" + "=" * 80)
    print("PART A AND PART B - FINAL DESIGN COMPARISON")
    print("=" * 80)
    print(f"{'Parameter':<34} {'Part A':>15} {'Part B':>15}")
    print("-" * 80)

    row("Pipe diameter", part_a["diameter"], part_b["diameter"], "m")
    row("Number of pipes", part_a["number_of_pipes"], part_b["number_of_pipes"])
    row("Solids concentration",
        part_a["concentration"]*100, part_b["concentration"]*100, "%")
    row("Mixture velocity",
        part_a["velocity"], part_b["velocity"], "m/s")
    row("Water flow",
        part_a["water_flow"]*3600, part_b["water_flow"]*3600, "m3/hour")
    row("Pressure gradient",
        part_a["power"]["pressure_gradient"]/1000,
        part_b["power"]["pressure_gradient"]/1000, "kPa/m")
    row("Pressure drop",
        part_a["power"]["pressure_drop"]/1e6,
        part_b["power"]["pressure_drop"]/1e6, "MPa")
    row("Shaft power",
        part_a["power"]["shaft_power"]/1e6,
        part_b["power"]["shaft_power"]/1e6, "MW")
    row("Specific energy",
        part_a["power"]["specific_energy"],
        part_b["power"]["specific_energy"], "kWh/(t.km)")

    print("=" * 80)

# ============================================================
# 9. PLOTS - OPTIMIZATION MAPS, PRESSURE CURVE, PROFILES
# ============================================================

def generate_plots(optimization, profile_a, profile_b):
    feasible = optimization["feasible"]
    diameters = optimization["diameters"]
    concentrations = optimization["concentrations"]

    # Collapse the feasible set to the best value across N for each (D,C).
    water_map = np.full((len(concentrations), len(diameters)), np.nan)
    power_map = np.full_like(water_map, np.nan)

    for item in feasible:
        i = int(np.argmin(np.abs(concentrations - item["concentration"])))
        j = int(np.argmin(np.abs(diameters - item["diameter"])))

        if np.isnan(water_map[i, j]) or item["water_flow"] < water_map[i, j]:
            water_map[i, j] = item["water_flow"]

        if np.isnan(power_map[i, j]) or item["power"]["shaft_power"] < power_map[i, j]:
            power_map[i, j] = item["power"]["shaft_power"]

    d_mesh, c_mesh = np.meshgrid(diameters, concentrations * 100.0)

    fig, ax = plt.subplots(figsize=(10, 6))
    image = ax.pcolormesh(
        d_mesh, c_mesh, water_map * 3600.0,
        shading="auto", cmap="viridis"
    )
    fig.colorbar(image, ax=ax, label="Water flow (m3/hour)")
    ax.scatter(
        optimization["part_a"]["diameter"],
        optimization["part_a"]["concentration"] * 100.0,
        marker="*", s=220, color="red", edgecolor="black",
        label="Part A optimum"
    )
    ax.set_xlabel("Pipe diameter (m)")
    ax.set_ylabel("Mean solids concentration (%)")
    ax.set_title("Feasible Design Map - Water Consumption")
    ax.legend()
    ax.grid(alpha=0.2)
    fig.tight_layout()

    fig, ax = plt.subplots(figsize=(10, 6))
    image = ax.pcolormesh(
        d_mesh, c_mesh, power_map / 1e6,
        shading="auto", cmap="plasma"
    )
    fig.colorbar(image, ax=ax, label="Pump shaft power (MW)")
    ax.scatter(
        optimization["part_b"]["diameter"],
        optimization["part_b"]["concentration"] * 100.0,
        marker="*", s=220, color="cyan", edgecolor="black",
        label="Part B optimum"
    )
    ax.set_xlabel("Pipe diameter (m)")
    ax.set_ylabel("Mean solids concentration (%)")
    ax.set_title("Feasible Design Map - Pumping Power")
    ax.legend()
    ax.grid(alpha=0.2)
    fig.tight_layout()

    # Pressure-gradient curve at Part B pipe diameter and concentration.
    design = optimization["part_b"]
    diameter = design["diameter"]
    concentration = design["concentration"]

    velocities = np.linspace(0.5, min(TY_MAX_VELOCITY, 6.7), 180)
    slurry_gradients = []
    water_gradients = []
    regimes = []

    for velocity in velocities:
        fw = calculate_water_fanning_factor(velocity, diameter)
        r = calculate_transition_numbers(
            velocity, diameter, concentration, fw
        )
        regime = identify_flow_regime(r)
        _, fm = calculate_slurry_fanning_factor(
            regime, velocity, diameter, concentration, fw
        )
        slurry_gradients.append(
            2.0 * fm * WATER_DENSITY * velocity**2 / diameter
        )
        water_gradients.append(
            2.0 * fw * WATER_DENSITY * velocity**2 / diameter
        )
        regimes.append(regime)

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(
        velocities, np.array(slurry_gradients) / 1000.0,
        label="Sand-water slurry", linewidth=2
    )
    ax.plot(
        velocities, np.array(water_gradients) / 1000.0,
        "--", label="Pure water", linewidth=2
    )
    ax.axvline(
        design["velocity"], linestyle=":", color="black",
        label="Part B operating velocity"
    )
    ax.set_xlabel("Mean velocity (m/s)")
    ax.set_ylabel("Pressure gradient (kPa/m)")
    ax.set_title(
        f"Pressure Gradient vs Velocity (D={diameter:.3f} m, "
        f"C={concentration*100:.1f}%)"
    )
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()

    # Concentration profiles for Part A and Part B.
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(
        profile_a["concentration_profile"] * 100.0,
        profile_a["y_over_D"],
        linewidth=2,
        label="Part A"
    )
    ax.plot(
        profile_b["concentration_profile"] * 100.0,
        profile_b["y_over_D"],
        linewidth=2,
        label="Part B"
    )
    ax.axvline(
        optimization["part_a"]["concentration"] * 100.0,
        linestyle="--", color="C0", alpha=0.8,
        label="Part A mean"
    )
    ax.axvline(
        optimization["part_b"]["concentration"] * 100.0,
        linestyle="--", color="C1", alpha=0.8,
        label="Part B mean"
    )
    ax.set_xlabel("Local solids concentration (%)")
    ax.set_ylabel("Normalized height y/D")
    ax.set_title("Vertical Solids Concentration Profiles")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()

    plt.show()

# ============================================================
# 10. MAIN PROGRAM - EXECUTE MODULES 1 TO 5
# ============================================================

def main():
    print("=" * 75)
    print("SAND HYDRAULIC TRANSPORT MODEL")
    print("MODULES 1, 2, 3, 4 AND 5")
    print("=" * 75)

    print("\nPROJECT INPUTS")
    print(f"Sand transport rate : {SAND_RATE_TPH:.1f} tonnes/hour")
    print(f"Pipeline length     : {PIPELINE_LENGTH_KM:.1f} km")
    print(f"Particle size       : {PARTICLE_DIAMETER_UM:.1f} micrometers")
    print(f"Sand density        : {SAND_DENSITY:.1f} kg/m3")
    print(f"Water density       : {WATER_DENSITY:.1f} kg/m3")
    print(f"Pipe roughness      : {PIPE_ROUGHNESS*1000:.4f} mm")
    print(f"Pump efficiency     : {PUMP_EFFICIENCY:.2f}")
    print(f"Safety factor       : {VELOCITY_SAFETY_FACTOR:.2f}")
    print(f"Durand FL           : {DURAND_FL:.2f} (assumed)")

    # Baseline reference calculation, matching the original Module 1 check.
    baseline_c = 0.20
    baseline_d = 0.10
    baseline_n = 1
    baseline = calculate_hydraulic_state(
        baseline_d, baseline_n, baseline_c
    )
    baseline_power = calculate_pressure_and_power(
        baseline_d, baseline
    )

    print("\nBASELINE CHECK (D=0.10 m, N=1, C=20%)")
    print("-" * 75)
    print(f"Sand volume flow       : {baseline['q_s']:.8f} m3/s")
    print(f"Water volume flow      : {baseline['q_w']:.8f} m3/s")
    print(f"Total slurry flow      : {baseline['q_m']:.8f} m3/s")
    print(f"Mixture velocity       : {baseline['velocity']:.6f} m/s")
    print(f"Reynolds number        : {baseline['reynolds']:.2f}")
    print(f"Water Fanning factor   : {baseline['fw']:.8f}")
    print(f"Flow regime            : {REGIME_NAMES[baseline['regime']]}")
    print(f"Slurry Fanning factor  : {baseline['fm']:.8f}")
    print(f"Pressure gradient      : {baseline_power['pressure_gradient']/1000:.5f} kPa/m")
    print(f"Pump shaft power       : {baseline_power['shaft_power']/1e6:.5f} MW")

    print("\nRUNNING MODULE 5 OPTIMIZATION...")
    optimization = optimize_designs()

    print("\n" + "=" * 75)
    print("MODULE 5 - AUTOMATIC DESIGN OPTIMIZATION")
    print("=" * 75)
    print(f"Total candidate designs : {optimization['total_candidates']}")
    print(f"Feasible designs found  : {optimization['feasible_count']}")

    part_a = optimization["part_a"]
    part_b = optimization["part_b"]

    print_design(part_a, "PART A - MINIMUM WATER CONSUMPTION")
    profile_a = print_module4(part_a, "PART A")

    print_design(part_b, "PART B - MINIMUM PUMPING POWER")
    profile_b = print_module4(part_b, "PART B")

    print_comparison(part_a, part_b)

    # Basic numerical validation of the concentration normalization.
    for label, profile in (("Part A", profile_a), ("Part B", profile_b)):
        error = abs(profile["area_average"] -
                    (part_a if label == "Part A" else part_b)["concentration"])
        print(
            f"{label} concentration-profile normalization error: "
            f"{error:.3e}"
        )
        if error > 1e-3:
            raise RuntimeError(
                f"{label} concentration profile failed normalization."
            )

    print("\nGENERATING OPTIMIZATION PLOTS...")
    generate_plots(optimization, profile_a, profile_b)

    print("\n" + "=" * 75)
    print("SIMULATION COMPLETED")
    print("=" * 75)
    print("Modules 1-5 executed.")
    print("Part A and Part B optimized.")
    print("Four plots generated.")
    print("\nIMPORTANT MODEL LIMITATIONS:")
    print("1. Durand FL=1.20 is an assumed chart value, not a universal constant.")
    print("2. Particle CD and free settling velocity use the project reference")
    print("   values for 200 micrometre quartz sand.")
    print("3. Module 4 uses the constant-diffusivity logistic approximation.")
    print("4. The design is an approximate grid optimum, not a detailed")
    print("   mechanical or transient pipeline design.")

if __name__ == "__main__":
    main()