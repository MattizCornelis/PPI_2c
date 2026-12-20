import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

fig_dir = "figures/sensitivity/"
data_dir = "data/sensitivity/"
samples = np.load(f"{data_dir}samples.npy")
save_csv = True
if save_csv:
    samp_csv = np.zeros((samples.shape[0] * samples.shape[1], samples.shape[2]))
    for i in range(samples.shape[0]):
        for j in range(samples.shape[1]):
            samp_csv[i * samples.shape[1] + j] = samples[i, j]
    df = pd.DataFrame(samp_csv)
    df.to_csv(f"{data_dir}samples.csv")

parameter_names = np.array(["m", "CMF", "Tint", "log_FeH", "log_CO", "Teq"])
variable_names = np.array(["m_out", "r_core", "r_atm_int", "R_tot", "T_surf", "T_core", "P_core", "g_surf"])
sample_numbers = np.arange(1, samples.shape[1] + 1, 1, dtype=int)
for i in range(samples.shape[0]):
    fig, ax = plt.subplots()
    for j in range(1, samples.shape[2]):
        if j != samples.shape[2] - 3 and j != samples.shape[2] - 2:
            scale = np.mean(samples[i, :, j])
            ax.plot(sample_numbers, samples[i, :, j] / scale, label=variable_names[j])
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.1), fancybox=True, ncol=5)
    fig.tight_layout()
    fig.savefig(f"{fig_dir}{parameter_names[i]}.png")
    plt.show()
