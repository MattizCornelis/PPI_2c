import numpy as np
import gastli.Coupling as cpl
import gastli.constants as cte
import matplotlib.pyplot as plt

exo_coupling = cpl.coupling(
    j_max=99,
    pow_law_formass=0.31,
)

fig_dir = "figures/exoplanet/"
data_dir = "data/exoplanet/"

m_exo = 317.83 * 1.08 # [m_earth]
CMF_exo = 0.149 # [-]
T_star = 3430 # [K]
R_star = 695.7e3 * 0.394 # [km]
a_exo = 1.495978707e8 * 0.0199 # [km]
Teq_exo = T_star * np.sqrt(R_star / (2 * a_exo)) # [K]
Tint_exo = 100. # [K]
log_FeH_exo = -2.0 # [-]
log_CO_exo = 1.8 # [-]
CO_exo = 10**(log_CO_exo) # [-]

exo_coupling.main(m_exo, CMF_exo, Teq_exo, Tint_exo, log_FeH=log_FeH_exo, CO=CO_exo)
m_exo_out = exo_coupling.Mtot # [m_earth]

r_j_e = 11.2 # [-]

R_bulk_exo = exo_coupling.Rbulk_Rjup * r_j_e # [R_earth]
R_tot_rearth = exo_coupling.Rtot * r_j_e # [R_earth]
g_surf = exo_coupling.g_surf_planet / 100.0 # [m/s^2]

r_grid = exo_coupling.myplanet.r
idx = exo_coupling.myplanet.intrf

# 1. Physical radii in Earth radii [R_earth]
r_core    = r_grid[idx[1] - 1] / cte.constants.r_e
r_atm_int = r_grid[idx[2] - 1] / cte.constants.r_e

print("--- GASTLI Exoplanet Approximation Results ---")
print(f"Total Mass [M_earth]:                   {m_exo_out:.4f}  (True: {m_exo})")
print(f"Core Radius [R_earth]:                  {r_core:.4f}")
print(f"Interior Atmosphere Radius [R_earth]:   {r_atm_int:.4f}")
print(f"Exterior Atmosphere Radius [R_earth]:   {R_tot_rearth:.4f}")
print(f"Surface Temperature [K]:                {exo_coupling.T_surf:.1f}")
print(f"Surface Gravity [m/s^2]:                {g_surf:.2f}")
print(f"Core Mass Fraction [%]:                 {CMF_exo*100:.4f} (True)")

xmax = r_j_e*exo_coupling.Rbulk_Rjup

# Plot interior profiles
fig = plt.figure(figsize=(6, 30))
# Panel 1: gravity
ax = fig.add_subplot(5, 1, 1)
plt.plot(exo_coupling.myplanet.r / cte.constants.r_e, exo_coupling.myplanet.g, '-', color='lime')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel(r'Gravity acceleration [$m/s^{2}$]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.nanmax(exo_coupling.myplanet.g))
# Panel 2: pressure
ax = fig.add_subplot(5, 1, 2)
plt.plot(exo_coupling.myplanet.r / cte.constants.r_e, exo_coupling.myplanet.P / 1e9, '-', color='blue')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel('Pressure [GPa]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.amax(exo_coupling.myplanet.P / 1e9))
# Panel 3: temperature
ax = fig.add_subplot(5, 1, 3)
plt.plot(exo_coupling.myplanet.r / cte.constants.r_e, exo_coupling.myplanet.T, '-', color='magenta')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel('Temperature [K]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.amax(exo_coupling.myplanet.T))
# Panel 4: density
ax = fig.add_subplot(5, 1, 4)
plt.plot(exo_coupling.myplanet.r / cte.constants.r_e, exo_coupling.myplanet.rho, '-', color='red')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel(r'Density [$kg/m^{3}$]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.nanmax(exo_coupling.myplanet.rho))
# Panel 5: entropy
ax = fig.add_subplot(5, 1, 5)
plt.plot(exo_coupling.myplanet.r / cte.constants.r_e, exo_coupling.myplanet.entropy/1e6, '-', color='black')
plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
plt.ylabel(r'Entropy [MJ/kg/K]', fontsize=16)
plt.xlim(0, xmax)
plt.ylim(0, 1.1 * np.nanmax(exo_coupling.myplanet.entropy/1e6))
# Save figure
fig.savefig(f'{fig_dir}interior_structure_profiles.pdf', bbox_inches='tight', format='pdf', dpi=1000)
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
fig.savefig(f'{fig_dir}/core_and_envelope.pdf', bbox_inches='tight', format='pdf', dpi=1000)
plt.close(fig)

# Plot atm. profiles
fig = plt.figure(figsize=(24, 6))
# Panel 1: temperature
ax = fig.add_subplot(1, 4, 1)
plt.plot(exo_coupling.myatmmodel.T_ode,exo_coupling.myatmmodel.P_ode/1e5, '-', color='black')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel(r'Temperature [K]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Panel 2: density
ax = fig.add_subplot(1, 4, 2)
plt.plot(exo_coupling.myatmmodel.rho_ode,exo_coupling.myatmmodel.P_ode/1e5, '-', color='blue')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel(r'Density [kg/m$^{3}$]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Panel 3: gravity
ax = fig.add_subplot(1, 4, 3)
plt.plot(exo_coupling.myatmmodel.g_ode,exo_coupling.myatmmodel.P_ode/1e5, '-', color='orange')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel('Gravity acceleration [m/s$^{2}$]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Panel 4: pressure and radius
ax = fig.add_subplot(1, 4, 4)
R_out = R_tot_rearth * cte.constants.r_e
plt.plot(exo_coupling.myatmmodel.r/R_out,exo_coupling.myatmmodel.P_ode/1e5, '-', color='red')
plt.ylabel(r'Pressure [bar]', fontsize=16)
plt.xlabel('Radius [$R_{exo}$]', fontsize=16)
ax.invert_yaxis()
ax.set_yscale('log')
plt.ylim(1e3,2e-2)
# Save figure
fig.savefig(f'{fig_dir}atmospheric_profiles.pdf', bbox_inches='tight', format='pdf', dpi=1000)
plt.close(fig)