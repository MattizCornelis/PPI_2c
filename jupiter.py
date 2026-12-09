import numpy as np
import gastli.Coupling as cpl
import gastli.constants as cte
import matplotlib.pyplot as plt

jup_coupling = cpl.coupling(
    j_max=99,
    pow_law_formass=0.31,
)

M_jup = 317.83 # fact sheet
M_core_jup = np.mean(np.array([4.2, 0, 1.5, 10.0, 4.3, 5.8])) # Begenal 2004 (may need better source)
CMF = M_core_jup / M_jup
T_star = 5772 # fact sheet
R_star = 695.7e3 # fact sheet
a_jup = 778.479e6 # fact sheet
Teq = T_star * np.sqrt(R_star / (2 * a_jup))
Tint = 100. # Thorngren 2020

jup_coupling.main(M_jup, CMF, Teq, Tint)

r_j_e = 11.209 # fact sheet

R_bulk_rearth = jup_coupling.Rbulk_Rjup * r_j_e
R_tot_rearth = jup_coupling.Rtot * r_j_e
g_surf_ms2 = jup_coupling.g_surf_planet / 100.0

r_grid = jup_coupling.myplanet.r
idx = jup_coupling.myplanet.intrf

# 1. Physical radii in Earth radii [R_earth]
r_core    = r_grid[idx[1] - 1] / cte.constants.r_e
r_atm_int = r_grid[idx[2] - 1] / cte.constants.r_e

print("--- GASTLI jup Approximation Results ---")
print(f"Total Mass [M_earth]:                   {jup_coupling.Mtot:.4f}  (True: {M_jup})")
print(f"Core Radius [R_earth]:                  {r_core:.4f}")
print(f"Interior Atmosphere Radius [R_earth]:   {r_atm_int:.4f}")
print(f"Exterior Atmosphere Radius [R_earth]:   {R_tot_rearth:.4f}")
print(f"Surface Temperature [K]:                {jup_coupling.T_surf:.1f}")
print(f"Surface Gravity [m/s^2]:                {g_surf_ms2:.2f}")
print(f"Core Mass Fraction [%]:                     {CMF*100:.4f}")
xmax = r_j_e*jup_coupling.Rbulk_Rjup

# Plot interior profiles
fig = plt.figure(figsize=(6, 30))
# Panel 1: gravity
ax = fig.add_subplot(5, 1, 1)
plt.plot(jup_coupling.myplanet.r / cte.constants.r_e, jup_coupling.myplanet.g, '-', color='lime')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel(r'Gravity acceleration [$m/s^{2}$]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.nanmax(jup_coupling.myplanet.g))
# Panel 2: pressure
ax = fig.add_subplot(5, 1, 2)
plt.plot(jup_coupling.myplanet.r / cte.constants.r_e, jup_coupling.myplanet.P / 1e9, '-', color='blue')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel('Pressure [GPa]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.amax(jup_coupling.myplanet.P / 1e9))
# Panel 3: temperature
ax = fig.add_subplot(5, 1, 3)
plt.plot(jup_coupling.myplanet.r / cte.constants.r_e, jup_coupling.myplanet.T, '-', color='magenta')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel('Temperature [K]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.amax(jup_coupling.myplanet.T))
# Panel 4: density
ax = fig.add_subplot(5, 1, 4)
plt.plot(jup_coupling.myplanet.r / cte.constants.r_e, jup_coupling.myplanet.rho, '-', color='red')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel(r'Density [$kg/m^{3}$]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.nanmax(jup_coupling.myplanet.rho))
# Panel 5: entropy
ax = fig.add_subplot(5, 1, 5)
plt.plot(jup_coupling.myplanet.r / cte.constants.r_e, jup_coupling.myplanet.entropy/1e6, '-', color='black')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel(r'Entropy [MJ/kg/K]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.nanmax(jup_coupling.myplanet.entropy/1e6))
# Save figure
fig.savefig('figures/jupiter/interior_structure_profiles.pdf', bbox_inches='tight', format='pdf', dpi=1000)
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
fig.savefig('figures/jupiter/core_and_envelope.pdf', bbox_inches='tight', format='pdf', dpi=1000)
plt.close(fig)

# Plot atm. profiles
fig = plt.figure(figsize=(24, 6))
# Panel 1: temperature
ax = fig.add_subplot(1, 4, 1)
plt.plot(jup_coupling.myatmmodel.T_ode,jup_coupling.myatmmodel.P_ode/1e5, '-', color='black')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel(r'Temperature [K]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Panel 2: density
ax = fig.add_subplot(1, 4, 2)
plt.plot(jup_coupling.myatmmodel.rho_ode,jup_coupling.myatmmodel.P_ode/1e5, '-', color='blue')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel(r'Density [kg/m$^{3}$]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Panel 3: gravity
ax = fig.add_subplot(1, 4, 3)
plt.plot(jup_coupling.myatmmodel.g_ode,jup_coupling.myatmmodel.P_ode/1e5, '-', color='orange')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel('Gravity acceleration [m/s$^{2}$]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Panel 4: pressure and radius
ax = fig.add_subplot(1, 4, 4)
# Rjup = 7.149e7    # jupiter radius in m
plt.plot(jup_coupling.myatmmodel.r/7.149e7,jup_coupling.myatmmodel.P_ode/1e5, '-', color='red')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel('Radius [$R_{Jup}$]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Save figure
fig.savefig('figures/jupiter/atmospheric_profiles.pdf', bbox_inches='tight', format='pdf', dpi=1000)
plt.close(fig)