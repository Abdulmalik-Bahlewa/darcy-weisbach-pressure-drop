import math


def calculate_reynolds(velocity: float, diameter: float, kinematic_viscosity: float) -> float:
    """Calculate dimensionless Reynolds number: Re = (V * D) / nu."""
    if diameter <= 0 or kinematic_viscosity <= 0:
        raise ValueError("Diameter and kinematic viscosity must be positive numbers.")
    return (velocity * diameter) / kinematic_viscosity


def classify_flow(reynolds: float) -> str:
    """Classify pipe flow regime based on Reynolds number."""
    if reynolds < 0:
        raise ValueError("Reynolds number cannot be negative.")
    if reynolds < 2300:
        return "Laminar"
    elif reynolds <= 4000:
        return "Transitional"
    else:
        return "Turbulent"


def friction_factor_colebrook(
    reynolds: float,
    relative_roughness: float,
    tol: float = 1e-10,
    max_iter: int = 100,
) -> float:
    """Solve the Colebrook-White equation iteratively for Darcy friction factor f."""
    if reynolds <= 0:
        raise ValueError("Reynolds number must be positive for Colebrook-White.")
    if relative_roughness < 0:
        raise ValueError("Relative roughness cannot be negative.")

    f = (-1.8 * math.log10((relative_roughness / 3.7) ** 1.11 + 6.9 / reynolds)) ** -2

    for _ in range(max_iter):
        inv_sqrt_f = 1.0 / math.sqrt(f)
        lhs = inv_sqrt_f
        rhs = -2.0 * math.log10(relative_roughness / 3.7 + 2.51 / (reynolds * math.sqrt(f)))
        diff = lhs - rhs

        if abs(diff) < tol:
            break

        df_inv_sqrt = -0.5 * (f ** -1.5)
        denom_log = relative_roughness / 3.7 + 2.51 / (reynolds * math.sqrt(f))
        d_rhs_df = (-2.0 / math.log(10.0)) * (1.0 / denom_log) * (-2.51 / (reynolds * (f ** 1.5)))
        deriv = df_inv_sqrt - d_rhs_df

        if deriv != 0:
            f_new = f - diff / deriv
            if f_new > 0:
                f = f_new

    return f


def calculate_friction_factor(reynolds: float, roughness: float, diameter: float) -> tuple[float, str]:
    """Compute Darcy friction factor f and note the method used."""
    regime = classify_flow(reynolds)
    rel_roughness = roughness / diameter

    if regime == "Laminar":
        f = 64.0 / reynolds
        method = "Hagen-Poiseuille (f = 64 / Re)"
    else:
        f = friction_factor_colebrook(reynolds, rel_roughness)
        method = "Colebrook-White (iterative)"

    return f, method


def calculate_darcy_weisbach(
    length: float,
    diameter: float,
    velocity: float,
    density: float,
    kinematic_viscosity: float,
    roughness: float = 0.0,
    gravity: float = 9.81,
) -> dict:
    """Compute head loss (m) and pressure drop (Pa, kPa, bar) in a straight horizontal circular pipe."""
    if length < 0 or diameter <= 0 or velocity < 0 or density <= 0 or kinematic_viscosity <= 0 or roughness < 0:
        raise ValueError("Invalid physical input parameters; check signs and non-zero denominators.")

    re = calculate_reynolds(velocity, diameter, kinematic_viscosity)
    regime = classify_flow(re)
    f, method = calculate_friction_factor(re, roughness, diameter)

    head_loss_m = f * (length / diameter) * (velocity ** 2) / (2.0 * gravity)
    pressure_drop_pa = density * gravity * head_loss_m

    return {
        "reynolds_number": re,
        "flow_regime": regime,
        "relative_roughness": roughness / diameter,
        "friction_factor": f,
        "friction_method": method,
        "head_loss_m": head_loss_m,
        "pressure_drop_pa": pressure_drop_pa,
        "pressure_drop_kpa": pressure_drop_pa / 1000.0,
        "pressure_drop_bar": pressure_drop_pa / 100000.0,
    }


def format_report(inputs: dict, results: dict) -> str:
    """Format input parameters and calculated outputs into a readable text report."""
    lines = [
        "=" * 60,
        "DARCY-WEISBACH PIPE PRESSURE DROP & HEAD LOSS REPORT",
        "=" * 60,
        "[Inputs]",
        f"  Pipe Length (L)             : {inputs['length']:.4f} m",
        f"  Pipe Diameter (D)           : {inputs['diameter']:.6f} m",
        f"  Mean Velocity (V)           : {inputs['velocity']:.4f} m/s",
        f"  Fluid Density (rho)         : {inputs['density']:.2f} kg/m^3",
        f"  Kinematic Viscosity (nu)    : {inputs['kinematic_viscosity']:.6e} m^2/s",
        f"  Absolute Roughness (eps)    : {inputs['roughness']:.6e} m",
        f"  Gravity (g)                 : {inputs['gravity']:.2f} m/s^2",
        "-" * 60,
        "[Results]",
        f"  Reynolds Number (Re)        : {results['reynolds_number']:.2f}",
        f"  Flow Regime                 : {results['flow_regime']}",
        f"  Relative Roughness (eps/D)  : {results['relative_roughness']:.6e}",
        f"  Darcy Friction Factor (f)   : {results['friction_factor']:.6f} ({results['friction_method']})",
        f"  Head Loss (h_f)             : {results['head_loss_m']:.4f} m",
        f"  Pressure Drop (Delta P)     : {results['pressure_drop_pa']:.2f} Pa "
        f"({results['pressure_drop_kpa']:.4f} kPa | {results['pressure_drop_bar']:.6f} bar)",
        "=" * 60,
    ]
    return "\n".join(lines)


def run_sample_cases() -> str:
    """Run sample cases covering Laminar, Transitional, and Turbulent flow regimes."""
    cases = [
        {
            "name": "Case 1: Laminar Flow (Water at 20 C in narrow tube)",
            "inputs": {
                "length": 10.0,
                "diameter": 0.01,
                "velocity": 0.15,
                "density": 998.2,
                "kinematic_viscosity": 1.004e-6,
                "roughness": 1.5e-6,
                "gravity": 9.81,
            },
        },
        {
            "name": "Case 2: Transitional Flow",
            "inputs": {
                "length": 25.0,
                "diameter": 0.05,
                "velocity": 0.06,
                "density": 998.2,
                "kinematic_viscosity": 1.004e-6,
                "roughness": 4.5e-5,
                "gravity": 9.81,
            },
        },
        {
            "name": "Case 3: Turbulent Flow (Commercial steel pipe)",
            "inputs": {
                "length": 100.0,
                "diameter": 0.15,
                "velocity": 2.2,
                "density": 998.2,
                "kinematic_viscosity": 1.004e-6,
                "roughness": 4.5e-5,
                "gravity": 9.81,
            },
        },
    ]

    all_reports = []
    for case in cases:
        res = calculate_darcy_weisbach(**case["inputs"])
        all_reports.append(f"\n### {case['name']}\n" + format_report(case["inputs"], res))

    return "\n".join(all_reports)


if __name__ == "__main__":
    output_text = run_sample_cases()
    print(output_text)

    with open("sample_outputs.txt", "w", encoding="utf-8") as f:
        f.write(output_text.strip() + "\n")
