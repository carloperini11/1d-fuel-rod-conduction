# 1D Fuel Pin Heat Conduction

Steady-state radial temperature solver T(r) for a three-region cylindrical fuel pin UO_2 pellet, He gap, Zircaloy cladding) under uniform volumetric heat generation. Benchmarks a 1D cylindrical finite-difference discretization against the closed-form thermal-resistance solution.

![Temperature Profile](profile.png)

## Run
```bash
pip install numpy matplotlib
python fuel_pin_1d.py
```
