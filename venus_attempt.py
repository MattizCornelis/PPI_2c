import numpy as np
import gastli.Coupling as cpl
import gastli.constants as cte
import matplotlib.pyplot as plt

venus_coupling = cpl.coupling(
    j_max=99,
    pow_law_formass=0.31,
)

M_venus = 0.815
CMF = 0.99
T_star = 5772
R_star = 7.0e5
a_venus = 108.210e6
Teq = T_star * np.sqrt(R_star / (2 * a_venus))
q = 0.022
sig = 5.67e-8
Tint = (q / sig) ** (1 / 4)

venus_coupling.main(M_venus, CMF, Teq, Tint)

r_j = 7.1492e9
r_e = 6.3781e8
r_j_e = r_j / r_e

R_bulk_rearth = venus_coupling.Rbulk_Rjup * r_j_e
R_tot_rearth = venus_coupling.Rtot * r_j_e
g_surf_ms2 = venus_coupling.g_surf_planet / 100.0

r_grid = venus_coupling.myplanet.r
idx = venus_coupling.myplanet.intrf

# 1. Physical radii in Earth radii [R_earth]
r_core    = r_grid[idx[1] - 1] / cte.constants.r_e
r_atm_int = r_grid[idx[2] - 1] / cte.constants.r_e

print("--- GASTLI Venus Approximation Results ---")
print(f"Total Mass [M_earth]:        {venus_coupling.Mtot:.4f}  (True: 0.8150)")
print(f"Core Radius [R_earth]:       {r_core:.4f}  (True: 0.9499)")
print(f"Interior Atmosphere Radius [R_earth]:       {r_atm_int:.4f}")
print(f"Interior Atmosphere Radius [R_earth]:      {R_tot_rearth:.4f}")
print(f"Surface Temperature [K]:    {venus_coupling.T_surf:.1f}   (True surface: 737 K at 92 bar)")
print(f"Surface Gravity [m/s^2]:     {g_surf_ms2:.2f}    (True: 8.87)")

xmax = r_j_e*venus_coupling.Rbulk_Rjup

# Plot interior profiles
fig = plt.figure(figsize=(6, 30))
# Panel 1: gravity
ax = fig.add_subplot(5, 1, 1)
plt.plot(venus_coupling.myplanet.r / cte.constants.r_e, venus_coupling.myplanet.g, '-', color='lime')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel(r'Gravity acceleration [$m/s^{2}$]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.nanmax(venus_coupling.myplanet.g))
# Panel 2: pressure
ax = fig.add_subplot(5, 1, 2)
plt.plot(venus_coupling.myplanet.r / cte.constants.r_e, venus_coupling.myplanet.P / 1e9, '-', color='blue')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel('Pressure [GPa]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.amax(venus_coupling.myplanet.P / 1e9))
# Panel 3: temperature
ax = fig.add_subplot(5, 1, 3)
plt.plot(venus_coupling.myplanet.r / cte.constants.r_e, venus_coupling.myplanet.T, '-', color='magenta')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel('Temperature [K]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.amax(venus_coupling.myplanet.T))
# Panel 4: density
ax = fig.add_subplot(5, 1, 4)
plt.plot(venus_coupling.myplanet.r / cte.constants.r_e, venus_coupling.myplanet.rho, '-', color='red')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel(r'Density [$kg/m^{3}$]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.nanmax(venus_coupling.myplanet.rho))
# Panel 5: entropy
ax = fig.add_subplot(5, 1, 5)
plt.plot(venus_coupling.myplanet.r / cte.constants.r_e, venus_coupling.myplanet.entropy/1e6, '-', color='black')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel(r'Entropy [MJ/kg/K]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.nanmax(venus_coupling.myplanet.entropy/1e6))
# Save figure
fig.savefig('figures/venus/interior_structure_profiles.pdf', bbox_inches='tight', format='pdf', dpi=1000)
plt.close(fig)

# Plot planet core and envelope
fig = plt.figure(figsize=(6, 6))
ax = fig.add_subplot(1, 1, 1)
# Circles
circle3 = plt.Circle((0.5, 0.5), r_core, color='darkslategray')
circle2 = plt.Circle((0.5, 0.5), r_atm_int, color='teal')
circle1 = plt.Circle((0.5, 0.5), R_tot_rearth, color='mediumspringgreen')
ax.add_patch(circle1)
ax.add_patch(circle2)
ax.add_patch(circle3)
plt.tick_params(axis='both', which='both', bottom=False, top=False, \
             labelbottom=False, right=False, left=False, labelleft=False)
plt.axis('equal')
# Save figure
fig.savefig('figures/venus/core_and_envelope.pdf', bbox_inches='tight', format='pdf', dpi=1000)
plt.close(fig)

# Plot atm. profiles
fig = plt.figure(figsize=(24, 6))
# Panel 1: temperature
ax = fig.add_subplot(1, 4, 1)
plt.plot(venus_coupling.myatmmodel.T_ode,venus_coupling.myatmmodel.P_ode/1e5, '-', color='black')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel(r'Temperature [K]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Panel 2: density
ax = fig.add_subplot(1, 4, 2)
plt.plot(venus_coupling.myatmmodel.rho_ode,venus_coupling.myatmmodel.P_ode/1e5, '-', color='blue')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel(r'Density [kg/m$^{3}$]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Panel 3: gravity
ax = fig.add_subplot(1, 4, 3)
plt.plot(venus_coupling.myatmmodel.g_ode,venus_coupling.myatmmodel.P_ode/1e5, '-', color='orange')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel('Gravity acceleration [m/s$^{2}$]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Panel 4: pressure and radius
ax = fig.add_subplot(1, 4, 4)
# Rjup = 7.149e7    # jupiter radius in m
plt.plot(venus_coupling.myatmmodel.r/7.149e7,venus_coupling.myatmmodel.P_ode/1e5, '-', color='red')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel('Radius [$R_{Jup}$]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Save figure
fig.savefig('figures/venus/atmospheric_profiles.pdf', bbox_inches='tight', format='pdf', dpi=1000)
plt.close(fig)