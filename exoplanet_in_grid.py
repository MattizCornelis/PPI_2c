from dataclasses import dataclass
import numpy as np
import gastli.Coupling as cpl
import gastli.constants as cte
import matplotlib.pyplot as plt

@dataclass
class ExoplanetConstants():
    m = 317.83 * 1.08  # [m_earth]
    CMF = 0.149  # [-]
    T_star = 3430  # [K]
    R_star = 695.7e3 * 0.394  # [km]
    a = 1.495978707e8 * 0.0199  # [km]
    Tint = 100.  # [K]
    log_FeH = -1.9  # [-]
    log_CO = np.log10(0.55)  # [-]
    r_j_e = 11.2  # [-]
    CO: float  # [-]
    Teq: float  # [K]

    def __init__(self):
        self.Teq = self.T_star * np.sqrt(self.R_star / (2 * self.a))
        self.CO = 10 ** (self.log_CO)

def create_coupling(exo_coupling, ExoplanetConstants):
    exo_coupling.main(ExoplanetConstants.m, ExoplanetConstants.CMF, ExoplanetConstants.Teq,
                      ExoplanetConstants.Tint, log_FeH=ExoplanetConstants.log_FeH, CO=ExoplanetConstants.CO)

    m_exo_out = exo_coupling.Mtot  # [m_earth]

    R_bulk_exo = exo_coupling.Rbulk_Rjup * ExoplanetConstants.r_j_e  # [R_earth]
    R_tot_rearth = exo_coupling.Rtot * ExoplanetConstants.r_j_e  # [R_earth]
    g_surf = exo_coupling.g_surf_planet / 100.0  # [m/s^2]

    r_grid = exo_coupling.myplanet.r # [m]
    idx = exo_coupling.myplanet.intrf

    r_core = r_grid[idx[1] - 1] / cte.constants.r_e # [R_earth]
    r_atm_int = r_grid[idx[2] - 1] / cte.constants.r_e # [R_earth]

    T_surf = exo_coupling.T_surf # [K]

    g = exo_coupling.myplanet.g # [m/s^2]
    P = exo_coupling.myplanet.P # [Pa]
    P_core = P[0] # [Pa]
    T = exo_coupling.myplanet.T # [K]
    T_core = T[0] # [K]
    rho = exo_coupling.myplanet.rho # [kg/m^3]
    entropy = exo_coupling.myplanet.entropy # [J/kg/K]

    P_atm = exo_coupling.myatmmodel.P_ode # [Pa]
    T_atm = exo_coupling.myatmmodel.T_ode # [K]
    rho_atm = exo_coupling.myatmmodel.rho_ode # [kg/m^3]
    g_atm = exo_coupling.myatmmodel.g_ode # [m/s^2]
    r_grid_atm = exo_coupling.myatmmodel.r # [m]

    coup_exo = {
        "m_out": m_exo_out,
        "R_bulk": R_bulk_exo,
        "R_tot": R_tot_rearth,
        "g_surf": g_surf,
        "r_grid": r_grid,
        "idx": idx,
        "r_core": r_core,
        "r_atm_int": r_atm_int,
        "T_surf": T_surf,
        "T_core": T_core,
        "P_core": P_core,
        "g": g,
        "P": P,
        "T": T,
        "rho": rho,
        "entropy": entropy,
        "P_atm": P_atm,
        "T_atm": T_atm,
        "rho_atm": rho_atm,
        "g_atm": g_atm,
        "r_grid_atm": r_grid_atm,
    }

    return coup_exo

def print_coupling(ExoplanetConstants, coup_exo):

    print("--- GASTLI Exoplanet Approximation Results ---")
    print(f"Total Mass [M_earth]:                   {coup_exo["m_out"]:.4f}  (True: {ExoplanetConstants.m})")
    print(f"Core Radius [R_earth]:                  {coup_exo["r_core"]:.4f}")
    print(f"Bulk Radius [R_earth]:                  {coup_exo["R_bulk"]:.4f}")
    print(f"Total Radius [R_earth]:                 {coup_exo["R_tot"]:.4f}")
    print(f"Surface Temperature [K]:                {coup_exo["T_surf"]:.1f}")
    print(f"Surface Gravity [m/s^2]:                {coup_exo["g_surf"]:.2f}")
    print(f"Core Mass Fraction [%]:                 {ExoplanetConstants.CMF*100:.4f} (True)")

def plot_int_prop(coup_exo, fig_dir):

    xmax = coup_exo["R_bulk"]

    fig = plt.figure(figsize=(30, 6))

    ax = fig.add_subplot(1, 5, 1)
    plt.plot(coup_exo["r_grid"] / cte.constants.r_e, coup_exo["g"], '-', color='lime')
    plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
    plt.ylabel(r'Gravity acceleration [$m/s^{2}$]', fontsize=16)
    plt.xlim(0, xmax)
    plt.ylim(0, 1.1 * np.nanmax(coup_exo["g"]))

    ax = fig.add_subplot(1, 5, 2)
    plt.plot(coup_exo["r_grid"] / cte.constants.r_e, coup_exo["P"] / 1e9, '-', color='blue')
    plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
    plt.ylabel('Pressure [GPa]', fontsize=16)
    plt.xlim(0, xmax)
    plt.ylim(0, 1.1 * np.amax(coup_exo["P"] / 1e9))

    ax = fig.add_subplot(1, 5, 3)
    plt.plot(coup_exo["r_grid"] / cte.constants.r_e, coup_exo["T"], '-', color='magenta')
    plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
    plt.ylabel('Temperature [K]', fontsize=16)
    plt.xlim(0, xmax)
    plt.ylim(0, 1.1 * np.amax(coup_exo["T"]))

    ax = fig.add_subplot(1, 5, 4)
    plt.plot(coup_exo["r_grid"] / cte.constants.r_e, coup_exo["rho"], '-', color='red')
    plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
    plt.ylabel(r'Density [$kg/m^{3}$]', fontsize=16)
    plt.xlim(0, xmax)
    plt.ylim(0, 1.1 * np.nanmax(coup_exo["rho"]))
    # Panel 5: entropy
    ax = fig.add_subplot(1, 5, 5)
    plt.plot(coup_exo["r_grid"] / cte.constants.r_e, coup_exo["entropy"] / 1e6, '-', color='black')
    plt.xlabel(r'Radius [$R_{\oplus}$]', fontsize=16)
    plt.ylabel(r'Entropy [MJ/kg/K]', fontsize=16)
    plt.xlim(0, xmax)
    plt.ylim(0, 1.1 * np.nanmax(coup_exo["entropy"] / 1e6))
    # Save figure
    fig.savefig(f'{fig_dir}interior_structure_profiles.pdf', bbox_inches='tight', format='pdf', dpi=1000)
    plt.close(fig)

def show_struct(coup_exo, fig_dir):

    fig = plt.figure(figsize=(6, 6))
    ax = fig.add_subplot(1, 1, 1)

    circle3 = plt.Circle((0.5, 0.5), coup_exo["r_core"], color='darkslategray')
    circle2 = plt.Circle((0.5, 0.5), coup_exo["r_atm_int"], color='teal')
    circle1 = plt.Circle((0.5, 0.5), coup_exo["R_tot"], color='mediumspringgreen')
    ax.add_patch(circle1)
    ax.add_patch(circle2)
    ax.add_patch(circle3)
    plt.tick_params(axis='both', which='both', bottom=False, top=False, \
                 labelbottom=False, right=False, left=False, labelleft=False)
    plt.axis('equal')
    # Save figure
    fig.savefig(f'{fig_dir}/core_and_envelope.pdf', bbox_inches='tight', format='pdf', dpi=1000)
    plt.close(fig)

def plot_atm_prof(coup_exo, fig_dir):
    fig = plt.figure(figsize=(24, 6))
    # Panel 1: temperature
    ax = fig.add_subplot(1, 4, 1)
    plt.plot(coup_exo["T_atm"], coup_exo["P_atm"]/1e5, '-', color='black')
    plt.ylabel(r'Pressure [bar]', fontsize=16)
    plt.xlabel(r'Temperature [K]', fontsize=16)
    ax.invert_yaxis()
    ax.set_yscale('log')
    plt.ylim(1e3,2e-2)
    # Panel 2: density
    ax = fig.add_subplot(1, 4, 2)
    plt.plot(coup_exo["rho_atm"], coup_exo["P_atm"]/1e5, '-', color='blue')
    plt.ylabel(r'Pressure [bar]', fontsize=16)
    plt.xlabel(r'Density [kg/m$^{3}$]', fontsize=16)
    ax.invert_yaxis()
    ax.set_yscale('log')
    plt.ylim(1e3,2e-2)
    # Panel 3: gravity
    ax = fig.add_subplot(1, 4, 3)
    plt.plot(coup_exo["g_atm"], coup_exo["P_atm"]/1e5, '-', color='orange')
    plt.ylabel(r'Pressure [bar]', fontsize=16)
    plt.xlabel('Gravity acceleration [m/s$^{2}$]', fontsize=16)
    ax.invert_yaxis()
    ax.set_yscale('log')
    plt.ylim(1e3,2e-2)
    # Panel 4: pressure and radius
    ax = fig.add_subplot(1, 4, 4)
    R_out = coup_exo["R_tot"] * cte.constants.r_e
    plt.plot(coup_exo["r_grid_atm"]/R_out, coup_exo["P_atm"]/1e5, '-', color='red')
    plt.ylabel(r'Pressure [bar]', fontsize=16)
    plt.xlabel('Radius [$R_{exo}$]', fontsize=16)
    ax.invert_yaxis()
    ax.set_yscale('log')
    plt.ylim(1e3,2e-2)
    # Save figure
    fig.savefig(f'{fig_dir}atmospheric_profiles.pdf', bbox_inches='tight', format='pdf', dpi=1000)
    plt.close(fig)

if __name__ == "__main__":
    exo_coupling = cpl.coupling(
        j_max=99,
        pow_law_formass=0.31,
    )

    fig_dir = "figures/exoplanet_in_grid/"
    data_dir = "data/exoplanet/"

    exo_const = ExoplanetConstants()

    coup_exo = create_coupling(exo_coupling, exo_const)
    print_coupling(exo_const, coup_exo)
    plot_int_prop(coup_exo, fig_dir)
    show_struct(coup_exo, fig_dir)
    plot_atm_prof(coup_exo, fig_dir)