# Pipe Pressure Drop & Head Loss Calculator (Darcy-Weisbach)

A Python implementation to compute frictional head loss ($h_f$) and pressure drop ($\Delta P$) along straight, horizontal circular pipes using the **Darcy-Weisbach equation**, accounting for flow regime classification and friction factor evaluation.

## Engineering Problem & Governing Equations

### 1. Reynolds Number & Flow Regime
The flow regime inside a circular pipe of diameter $D$ carrying a fluid with mean velocity $V$ and kinematic viscosity $\nu$ is characterized by the Reynolds number:

$$\text{Re} = \frac{V D}{\nu}$$

* **Laminar:** $\text{Re} < 2300$
* **Transitional:** $2300 \le \text{Re} \le 4000$
* **Turbulent:** $\text{Re} > 4000$

### 2. Darcy Friction Factor ($f$)
* **Laminar flow ($\text{Re} < 2300$):** Computed analytically via the Hagen-Poiseuille relation:
  $$f = \frac{64}{\text{Re}}$$
* **Transitional & Turbulent flow ($\text{Re} \ge 2300$):** Evaluated iteratively using the **Colebrook-White equation** (initialized with the Haaland approximation):
  $$\frac{1}{\sqrt{f}} = -2 \log_{10}\left(\frac{\varepsilon / D}{3.7} + \frac{2.51}{\text{Re}\sqrt{f}}\right)$$

### 3. Head Loss and Pressure Drop
Frictional head loss along a straight pipe of length $L$ is given by the Darcy-Weisbach equation:

$$h_f = f \frac{L}{D} \frac{V^2}{2g}$$

For a horizontal pipe with negligible elevation change, the frictional pressure drop is:

$$\Delta P = \rho g h_f = f \frac{L}{D} \frac{\rho V^2}{2}$$

## Key Engineering Assumptions
* Steady, incompressible, single-phase Newtonian flow inside a full circular pipe.
* Straight pipe section with uniform cross-sectional area and constant wall roughness $\varepsilon$; minor losses (bends, valves, fittings) are excluded.
* Horizontal orientation ($\Delta z = 0$) when converting head loss $h_f$ directly to pressure drop $\Delta P$.
* Constant fluid properties ($\rho$, $\nu$) over the evaluated pipe segment.

## Repository Structure
* `pressure_drop.py`: Core calculation functions, flow regime classifier, iterative Colebrook-White solver, and sample runner.
* `sample_outputs.txt`: Saved text output from running representative test cases across flow regimes.
* `README.md`: Technical documentation, equations, assumptions, and usage instructions.

## How to Run
Run the script directly using Python 3 (standard library only; no third-party packages required):

```bash
python pressure_drop.py
