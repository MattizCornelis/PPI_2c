import gastli.Thermal_evolution as therm
import numpy as np
import exoplanet as exo

exo_const = exo.ExoplanetConstants()
data_dir = "data/thermal_evo/"
fig_dir = "figures/thermal_evo/"

# Create thermal evolution class object
my_therm_obj = therm.thermal_evolution()
# Input for interior
M_P = exo_const.m     # Earth units
# Equilibrium temperatures
Teqpl = exo_const.Teq
# Core mass fraction
CMF = exo_const.CMF
log_FeH = exo_const.log_FeH
Tint_array = np.asarray([50.,60.,70.,80., 100., 110., 120., 130., 140., 160., 150., 160., 200., 240., 300., 349.])
# Run sequence of interior models at different internal temperatures
my_therm_obj.main(M_P, CMF, Teqpl, Tint_array, log_FeH=log_FeH)
# Recommended: save sequence of interior models in case thermal evol eq. solver stops
Rjup = exo_const.r_j_e  # Jupiter radius in Earth units
data = np.zeros((len(my_therm_obj.f_S),7))
data[:,0] = my_therm_obj.f_S
data[:,1] = my_therm_obj.s_mean_TE
data[:,2] = my_therm_obj.s_top_TE
data[:,3] = my_therm_obj.Tint_array
data[:,4] = my_therm_obj.Rtot_TE*Rjup
data[:,5] = my_therm_obj.Rbulk_TE*Rjup
data[:,6] = my_therm_obj.Tsurf_TE
fmt = '%1.4e','%1.4e','%1.4e','%1.4e','%1.4e','%1.4e','%1.4e'
np.savetxt(f'{data_dir}thermal_sequence_HATP26b_CMF50_20xsolar.dat', data,header='f_S s_mean_TE s_top_TE Tint Rtot Rbulk    Tsurf',comments='',fmt=fmt)