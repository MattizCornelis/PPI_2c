from dataclasses import dataclass
import numpy as np
import gastli.Coupling as cpl
import gastli.constants as cte
import matplotlib.pyplot as plt
import exoplanet_in_grid as exo
import os

@dataclass
class ExoplanetConstants():
    r_j_e = 11.2  # [-]
    m: float # [m_earth]
    CMF: float # [-]
    T_star: float # [K]
    R_star: float # [km]
    a: float  # [km]
    Tint: float  # [K]
    log_FeH: float  # [-]
    log_CO: float  # [-]
    CO: float  # [-]
    Teq: float  # [K]

    def __init__(self, m, CMF, Tint, log_FeH, log_CO, Teq=None, T_star=None, R_star=None, a=None):
        self.m = m
        self.CMF = CMF
        self.T_star = T_star
        self.R_star = R_star
        self.a = a
        self.Tint = Tint
        self.log_FeH = log_FeH
        self.log_CO = log_CO
        if Teq is None and T_star is not None and R_star is not None and a is not None:
            self.Teq = self.T_star * np.sqrt(self.R_star / (2 * self.a))
        elif Teq is None:
            raise ValueError("T_eq cannot be calculated")
        else:
            self.Teq = Teq
        self.CO = 10 ** (log_CO)


def sensitivity(baseline, nsamples, varis):
    ms = np.linspace(0.8 * baseline[0], 1.2 * baseline[0], nsamples)
    CMFs = np.linspace(0.8 * baseline[1], 1.2 * baseline[1], nsamples)
    Tints = np.linspace(0.8 * baseline[2], 1.2 * baseline[2], nsamples)
    log_FeHs = np.linspace(baseline[3] + np.log10(0.8), baseline[3] + np.log10(1.2), nsamples)
    log_COs = np.linspace(baseline[4] + np.log10(0.8), baseline[4] + np.log10(1.2), nsamples)
    Teqs = np.linspace(0.8 * baseline[5], 1.2 * baseline[5], nsamples)

    nodes = np.array([ms, CMFs, Tints, log_FeHs, log_COs, Teqs])
    samples = np.full((baseline.shape[0], nsamples, varis.shape[0]), np.nan)

    for i in range(baseline.shape[0]):
        for j in range(nsamples):
            print(f"Running parameter {i}, sample {j}")
            curr_node = baseline.copy()
            curr_node[i] = nodes[i, j]

            exo_const = ExoplanetConstants(
                curr_node[0], curr_node[1], curr_node[2], curr_node[3],
                curr_node[4], Teq=curr_node[5]
            )

            exo_coupling = cpl.coupling(j_max=99, pow_law_formass=0.31)

            coup_exo = exo.create_coupling(exo_coupling, exo_const)
            for k, var in enumerate(varis):
                samples[i, j, k] = coup_exo[var]

    return samples

if __name__ == "__main__":
    fig_dir = "figures/sensitivity/"
    data_dir = "data/sensitivity/"

    exo_base = exo.ExoplanetConstants()

    m_base = exo_base.m
    CMF_base = exo_base.CMF
    T_star_base = exo_base.T_star
    R_star_base = exo_base.R_star
    a_base = exo_base.a
    Tint_base = exo_base.Tint
    log_FeH_base = exo_base.log_FeH
    log_CO_base = exo_base.log_CO
    Teq_base = T_star_base * np.sqrt(R_star_base / (2 * a_base))

    baseline = np.array([m_base, CMF_base, Tint_base, log_FeH_base, log_CO_base, Teq_base])
    nsamples = 5
    varis = np.array(["m_out", "r_core", "r_atm_int", "R_tot", "T_surf", "T_core", "P_core", "g_surf"])

    samples = sensitivity(baseline, nsamples, varis)
    os.makedirs(data_dir, exist_ok=True)
    np.save(f"{data_dir}samples.npy", samples)
    print("Saved samples:", samples.shape)