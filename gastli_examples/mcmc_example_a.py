# Import coupling module
import gastli.Thermal_evolution as therm
# Other Python modules
import numpy as np
import os

Mjup = 318.
Rjup = 11.2
## Equilibrium temperature
Teqpl = 842.
# Input for interior
## mass in Mearth units
mass = np.arange(0.4*Mjup,1.05*Mjup,0.05*Mjup)
## CMF
CMFs = np.array([0.,0.1,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.6,0.8,0.99])
## log(Fe/H)
log_FeHs = np.array([-2.,0.,1.,1.99])
## Tint
Tint_array = np.array([50., 100., 200., 300., 349.])
# Loop for forward models
n_mrel = len(CMFs)*len(log_FeHs)*len(mass)
counter = 0
for i_cmf, CMF in enumerate(CMFs):
    for i_FeH, logFeH in enumerate(log_FeHs):
        for i_mass, M_P in enumerate(mass):
            counter = counter+1
            # File with thermal evolution
            file_name = "data/thermal_sequence_CMF_" + "{:4.2f}".format(CMF) + "_logFeH_" + "{:4.2f}".format(logFeH) +\
                      "_mass_" + "{:4.2f}".format(M_P) + ".dat"
            # Check that file does not exist to avoid overwrite
            answer = os.path.isfile(file_name)
            if answer == True:
               continue
           # Print message to monitor progress
            print('---------------')
            print('CMF = ', CMF)
            print('log(Fe/H) = ', logFeH)
            print('Mass [Mearth] = ', M_P)
            print('Sequence = ', counter, ' out of ', n_mrel)
            print('---------------')
            # Thermal evolution class object
            my_therm_obj = therm.thermal_evolution(pow_law_formass=0.315)
            my_therm_obj.main(M_P, CMF, Teqpl, Tint_array, CO=0.55, log_FeH=logFeH)
            my_therm_obj.solve_thermal_evol_eq()
            # Save sequence of interior models
            data = np.zeros((len(my_therm_obj.f_S), 11))
            data[:, 0] = my_therm_obj.f_S
            data[:, 1] = my_therm_obj.s_mean_TE
            data[:, 2] = my_therm_obj.s_top_TE
            data[:, 3] = my_therm_obj.Tint_array
            data[:, 4] = my_therm_obj.Rtot_TE*Rjup
            data[:, 5] = my_therm_obj.Rbulk_TE*Rjup
            data[:, 6] = my_therm_obj.Tsurf_TE
            data[:, 7] = my_therm_obj.age_points
            data[:, 8] = my_therm_obj.Zenv_TE
            data[:, 9] = my_therm_obj.Mtot_TE
            tmm = CMF + (1-CMF)*my_therm_obj.Zenv_TE
            data[:, 10] = tmm
            header0 = 'f_S s_mean_TE s_top_TE Tint_K Rtot_earth Rbulk_earth Tsurf_K Age_Gyrs Zenv Mtot_earth Zplanet'
            np.savetxt(file_name, data, header=header0, comments='',fmt = '%1.4e')