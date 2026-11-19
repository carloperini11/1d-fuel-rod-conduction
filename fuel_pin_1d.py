import numpy as np
import matplotlib.pyplot as plt

R_fuel = 4.10e-3   # m
R_gap = 4.18e-3    # m
R_clad = 4.75e-3   # m

k_fuel = 3.2       # W/(m K)
h_gap = 6500.0     # W/(m^2 K)
k_clad = 16.5      # W/(m K)
h_conv = 32000.0   # W/(m^2 K)
T_cool = 307.0     # C

q_lin = 18000.0    # W/m
q_vol = q_lin / (np.pi * R_fuel**2)

# Analytical solution (cylindrical thermal resistances + Fourier)
T_co = T_cool + q_lin / (2 * np.pi * R_clad * h_conv)
T_ci = T_co + (q_lin / (2 * np.pi * k_clad)) * np.log(R_clad / R_gap)
T_fo = T_ci + q_lin / (2 * np.pi * R_fuel * h_gap)

r_f = np.linspace(0, R_fuel, 100)
r_c = np.linspace(R_gap, R_clad, 30)

T_f_exact = T_fo + (q_vol / (4 * k_fuel)) * (R_fuel**2 - r_f**2)
T_c_exact = T_co + (q_lin / (2 * np.pi * k_clad)) * np.log(R_clad / r_c)

# 1D Finite-Difference solver in the fuel pellet
N = 20
r = np.linspace(0, R_fuel, N)
dr = r[1] - r[0]

A = np.zeros((N, N))
b = np.full(N, -q_vol / k_fuel)

A[0, 0] = -4.0 / dr**2
A[0, 1] = 4.0 / dr**2

for i in range(1, N - 1):
    A[i, i - 1] = 1.0 / dr**2 - 1.0 / (2.0 * r[i] * dr)
    A[i, i] = -2.0 / dr**2
    A[i, i + 1] = 1.0 / dr**2 + 1.0 / (2.0 * r[i] * dr)

A[-1, -1] = 1.0
b[-1] = T_fo

T_f_num = np.linalg.solve(A, b)

print(f"T_max (r=0): {T_f_exact[0]:.1f} °C")
print(f"T_fuel_out:  {T_fo:.1f} °C")
print(f"T_clad_out:  {T_co:.1f} °C")

plt.figure(figsize=(7, 4.5))
plt.plot(r_f * 1e3, T_f_exact, 'r-', label='UO2 pellet (analytical)')
plt.plot(r * 1e3, T_f_num, 'ko', markersize=4, label='UO2 pellet (1D FDM)')
plt.plot([R_fuel * 1e3, R_gap * 1e3], [T_fo, T_ci], 'k--', label='He gap')
plt.plot(r_c * 1e3, T_c_exact, 'b-', label='Zircaloy cladding')
plt.xlabel('Radius [mm]')
plt.ylabel('Temperature [°C]')
plt.title('Radial Temperature Profile in a Fuel Pin')
plt.grid(True, alpha=0.3)
plt.legend()
plt.tight_layout()
plt.savefig('profile.png', dpi=200)
