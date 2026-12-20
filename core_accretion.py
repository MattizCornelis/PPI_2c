import exoplanet as exo
import numpy as np
import matplotlib.pyplot as plt
import gastli.constants as cte
from dataclasses import dataclass
import gastli.Coupling as cpl

@dataclass
class ExoplanetConstants():
    m = 317.83 * 1.08  # [m_earth]
    CM = 25 # [m_earth] (Bitsch 2018)
    T_star = 3430  # [K]
    R_star = 695.7e3 * 0.394  # [km]
    a = 1.495978707e8 * 0.0199  # [km]
    Tint = 194.62  # [K]
    log_FeH = -0.55  # [-]
    log_CO = np.log10(0.55)  # [-]
    r_j_e = 11.2  # [-]
    CO: float  # [-]
    Teq: float  # [K]
    CMF: float # [-]

    def __init__(self):
        self.Teq = self.T_star * np.sqrt(self.R_star / (2 * self.a))
        self.CO = 10 ** (self.log_CO)
        self.CMF = self.CM / self.m

if __name__ == "__main__":
    exo_coupling = cpl.coupling(
        j_max=99,
        pow_law_formass=0.31,
    )

    fig_dir = "figures/core_accretion/"

    exo_const = ExoplanetConstants()

    coup_exo = exo.create_coupling(exo_coupling, exo_const)
    exo.print_coupling(exo_const, coup_exo)
    exo.plot_int_prop(coup_exo, fig_dir)
    exo.show_struct(coup_exo, fig_dir)
    exo.plot_atm_prof(coup_exo, fig_dir)