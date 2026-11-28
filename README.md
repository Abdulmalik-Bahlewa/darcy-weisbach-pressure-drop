# Pipe Pressure Drop & Head Loss Calculator (Darcy–Weisbach)

A **Fluid Mechanics (Mechanical & Civil Engineering)** Python implementation to compute frictional head loss ($h_f$) and pressure drop ($\Delta P$) along straight, horizontal circular pipes using the **Darcy–Weisbach equation**, accounting for flow regime classification and friction factor evaluation.

---

## 1. Engineering Problem & Governing Equations

### Engineering Domain
This tool addresses internal viscous pipe flow analysis in **Fluid Mechanics**, enabling engineers to size piping systems and evaluate pump head requirements across laminar, transitional, and turbulent regimes.

### Governing Equations

1. **Reynolds Number & Flow Regime**
   The flow regime inside a circular pipe of diameter $D$ carrying a fluid with mean velocity $V$ and kinematic viscosity $\nu$ is characterized by the Reynolds number:
   $$Re = \frac{V D}{\nu}$$
   - **Laminar:** $Re < 2300$
   - **Transitional:** $2300 \le Re \le 4000$
   - **Turbulent:** $Re > 4000$

2. **Darcy Friction Factor ($f$)**
   - **Laminar Flow ($Re < 2300$):** Computed analytically via the Hagen–Poiseuille relation:
     $$f = \frac{64}{Re}$$
   - **Transitional & Turbulent Flow ($Re \ge 2300$):** Evaluated iteratively using the **Colebrook–White equation** (initialized with the Haaland approximation):
     $$\frac{1}{\sqrt{f}} = -2 \log_{10}\left( \frac{\varepsilon / D}{3.7} + \frac{2.51}{Re \sqrt{f}} \right)$$

3. **Head Loss and Pressure Drop**
   Frictional head loss along a straight pipe of length $L$ is given by the Darcy–Weisbach equation:
   $$h_f = f \frac{L}{D} \frac{V^2}{2g}$$
   For a horizontal pipe with negligible elevation change, the frictional pressure drop is:
   $$\Delta P = \rho g h_f = f \frac{L}{D} \frac{\rho V^2}{2}$$

---

## 2. Program Inputs & Outputs

### User Inputs
The program accepts the following physical and geometric parameters (in SI units):
- **`pipe_length` ($L$):** Length of the pipe segment ($\text{m}$), must be $> 0$.
- **`pipe_diameter` ($D$):** Inner diameter of the circular pipe ($\text{m}$), must be $> 0$.
- **`velocity` ($V$):** Mean fluid flow velocity ($\text{m/s}$), must be $\ge 0$.
- **`fluid_density` ($\rho$):** Fluid mass density ($\text{kg/m}^3$), must be $> 0$.
- **`kinematic_viscosity` ($\nu$):** Fluid kinematic viscosity ($\text{m}^2/\text{s}$), must be $> 0$.
- **`roughness` ($\varepsilon$):** Pipe inner wall absolute roughness ($\text{m}$), must be $\ge 0$.
- **`gravity` ($g$):** Gravitational acceleration ($\text{m/s}^2$, default $= 9.81\ \text{m/s}^2$), must be $> 0$.

### Program Outputs
The program computes and returns/prints:
- **`reynolds_number` ($Re$):** Dimensionless Reynolds number.
- **`flow_regime`:** Flow classification (`Laminar`, `Transitional`, or `Turbulent`).
- **`relative_roughness` ($\varepsilon / D$):** Dimensionless pipe roughness ratio.
- **`friction_factor` ($f$):** Dimensionless Darcy friction factor and calculation method used.
- **`head_loss` ($h_f$):** Frictional head loss in meters ($\text{m}$).
- **`pressure_drop` ($\Delta P$):** Frictional pressure drop in Pascals ($\text{Pa}$), kilopascals ($\text{kPa}$), and $\text{bar}$.

---

## 3. Sample Run Results & Analytical Verification

Full console outputs for all three test cases are saved in [`sample_outputs.txt`](sample_outputs.txt). To verify accuracy, the program's outputs are compared against analytical / hand-calculated reference solutions:

| Test Case | Key Inputs ($L, D, V, \varepsilon$) | $Re$ & Regime | Expected $h_f$ (Hand Calc.) | Program $h_f$ | Expected $\Delta P$ (Hand Calc.) | Program $\Delta P$ | Error |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Case 1 (Laminar)** | $L = 10\text{ m},\ D = 0.01\text{ m}$<br>$V = 0.15\text{ m/s},\ \varepsilon = 1.5\times 10^{-6}\text{ m}$ | $1494.02$<br>Laminar | **$0.0491\text{ m}$** | **$0.0491\text{ m}$** | **$481.05\text{ Pa}$** | **$481.05\text{ Pa}$** | $0.00\%$ |
| **Case 2 (Transitional)** | $L = 25\text{ m},\ D = 0.05\text{ m}$<br>$V = 0.06\text{ m/s},\ \varepsilon = 4.5\times 10^{-5}\text{ m}$ | $2988.05$<br>Transitional | **$0.0041\text{ m}$** | **$0.0041\text{ m}$** | **$39.87\text{ Pa}$** | **$39.87\text{ Pa}$** | $0.00\%$ |
| **Case 3 (Turbulent)** | $L = 100\text{ m},\ D = 0.15\text{ m}$<br>$V = 2.20\text{ m/s},\ \varepsilon = 4.5\times 10^{-5}\text{ m}$ | $328685.26$<br>Turbulent | **$2.7680\text{ m}$** | **$2.7680\text{ m}$** | **$27104.91\text{ Pa}$** | **$27104.91\text{ Pa}$** | $0.00\%$ |

*(Fluid properties for all cases: Water at $20^\circ\text{C}$ with $\rho = 998.20\ \text{kg/m}^3$, $\nu = 1.004 \times 10^{-6}\ \text{m}^2/\text{s}$, and $g = 9.81\ \text{m/s}^2$.)*

---

## 4. Engineering Assumptions & Limitations

- Steady, incompressible, single-phase Newtonian fluid flow inside a full circular pipe.
- Straight horizontal pipe with uniform cross-sectional area and constant wall roughness (no minor losses from valves, bends, or fittings).
- Elevation difference $\Delta z = 0$ when converting head loss $h_f$ directly to pressure drop $\Delta P$.
- Fluid properties ($\rho, \nu$) remain constant over the evaluated pipe segment.
- Does not model compressible gas flow, multiphase flow, or non-circular conduits without hydraulic diameter conversion.

---

## 5. Project Structure & How to Run

- **`pressure_drop.py`**: Core calculation functions (`calculate_reynolds`, `classify_flow`, `calculate_friction_factor`, `calculate_darcy_weisbach`), input validation (`ValueError` on invalid/negative inputs), and formatted report generation.
- **`sample_outputs.txt`**: Saved console output from running representative test cases across all three flow regimes.
- **`README.md`**: Engineering documentation, equations, inputs/outputs specification, analytical verification, and usage instructions.

### How to Run
Requires **Python 3.8+** (uses Python's standard `math` library only; no third-party packages required):

```bash
python pressure_drop.py
```
