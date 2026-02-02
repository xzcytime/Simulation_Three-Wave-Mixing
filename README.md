# Three-Wave Mixing Simulation

## Overview

This project simulates the **three-wave mixing** process in nonlinear optics. When two intense laser beams with different frequencies (ω₁ and ω₂) interact in a nonlinear crystal, they generate a third wave with frequency ω₃ = ω₁ ± ω₂ (sum-frequency or difference-frequency generation).

The simulation solves the coupled wave equations that describe the energy transfer between the three interacting optical fields.

## Physical Background

### Coupled Wave Equations

The evolution of the three complex field amplitudes is governed by:

```
dA₁/dz = -i·κ₁·A₂·A₃*·exp(-i·Δk·z)
dA₂/dz = -i·κ₂·A₁·A₃*·exp(-i·Δk·z)
dA₃/dz = -i·κ₃·A₁·A₂·exp(i·Δk·z)
```

Where:
- **A₁, A₂, A₃**: Complex amplitudes of the three waves
- **κ₁, κ₂, κ₃**: Coupling coefficients (related to the nonlinear susceptibility χ⁽²⁾)
- **Δk = k₃ - k₁ - k₂**: Phase mismatch
- **z**: Propagation distance through the crystal

### Energy Conservation

The process obeys the **Manley-Rowe relations**, which ensure energy conservation:

```
ΔI₁/ω₁ = ΔI₂/ω₂ = -ΔI₃/ω₃
```

## Installation

1. Clone the repository:
```bash
git clone https://github.com/yourusername/Simulation_Three-Wave-Mixing.git
cd Simulation_Three-Wave-Mixing
```

2. Install dependencies:
```bash
pip install -r requirements.txt
```

## Usage

Run the simulation:

```bash
python three_wave_mixing.py
```

The script will:
1. Solve the coupled wave equations
2. Display the simulation results in the console
3. Generate a plot showing the intensity evolution
4. Save the plot as `three_wave_mixing_result.png`

## Customization

You can modify the simulation parameters in the `main()` function:

```python
# Coupling coefficients
kappa1 = 1.0  # for wave 1 (1/m)
kappa2 = 1.0  # for wave 2 (1/m)
kappa3 = 1.0  # for wave 3 (1/m)

# Phase mismatch (0 = perfect phase matching)
delta_k = 0.0  # (1/m)

# Initial amplitudes
A1_0 = 1.0 + 0j  # pump wave 1
A2_0 = 1.0 + 0j  # pump wave 2
A3_0 = 0.01 + 0j # seed wave 3

# Propagation distance
z_max = 0.01  # 10 mm
```

## Features

- ✅ Numerical solution of coupled ODE system using `scipy.integrate.solve_ivp`
- ✅ Accurate handling of complex field amplitudes
- ✅ Energy conservation verification (Manley-Rowe relations)
- ✅ Visualization of intensity evolution
- ✅ Configurable parameters for different scenarios

## Requirements

- Python 3.8+
- NumPy
- SciPy
- Matplotlib

## License

See [LICENSE](LICENSE) file for details.

## References

1. Boyd, R. W. (2008). *Nonlinear Optics* (3rd ed.). Academic Press.
2. Shen, Y. R. (1984). *The Principles of Nonlinear Optics*. Wiley-Interscience.
