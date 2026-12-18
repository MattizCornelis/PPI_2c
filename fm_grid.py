# Python modules
import numpy as np
import pandas as pd
import h5py
import exoplanet as exo
import gastli.constants as cte

exo_const = exo.ExoplanetConstants()
M_jup = 317.83 # fact sheet

Teq_exo = exo_const.Teq
r_j = exo_const.r_j_e * cte.constants.r_e

m_exo = exo_const.m
masses = np.arange(0.75*m_exo,1.25*m_exo,0.05*m_exo)

CMF_exo = exo_const.CMF
CMFs = np.array([0.,0.05,0.1,0.15,0.2,0.25,0.3,0.4,0.5,0.6,0.8,0.99])

log_FeH_exo = exo_const.log_FeH
log_FeHs = np.array([-2.,-1.,0.,1.])

Tint_exo = exo_const.Tint
Tint_array = np.array([50.,100.,200.,300.,349.])

n_mrel = len(CMFs)*len(log_FeHs)*len(masses)
counter = 0
n_masses  = len(masses)
n_logFeH = len(log_FeHs)
n_CMF= len(CMFs)
n_Tint = len(Tint_array)
# Create file
data_dir = "data/mcmc/"
file_name = "my_forward_model_grid.hdf5"
f = h5py.File(f"{data_dir}{file_name}", "w")
# Data sets
data_set_Rtot = f.create_dataset("Rtot", (n_CMF, n_logFeH, n_masses, n_Tint), dtype='f')
data_set_Rbulk = f.create_dataset("Rbulk", (n_CMF, n_logFeH, n_masses, n_Tint), dtype='f')
data_set_age = f.create_dataset("age", (n_CMF, n_logFeH, n_masses, n_Tint), dtype='f')
data_set_Tsurf = f.create_dataset("Tsurf", (n_CMF, n_logFeH, n_masses, n_Tint), dtype='f')
data_set_Mtot = f.create_dataset("Mtot", (n_CMF, n_logFeH, n_masses, n_Tint), dtype='f')
data_set_Zplanet = f.create_dataset("Zplanet", (n_CMF, n_logFeH, n_masses, n_Tint), dtype='f')
data_set_Zenv = f.create_dataset("Zenv", (n_CMF, n_logFeH, n_masses, n_Tint), dtype='f')
# Assign arrays for grid
f['CMF'] = CMFs
f['log_FeH'] = log_FeHs
f['mass'] = masses/M_jup
f['Tint'] = Tint_array
# Prepare loop to read output files and fill in data sets
n_mrel = n_CMF*n_logFeH*n_masses
for i_cmf, CMF in enumerate(CMFs):
    for i_FeH, logFeH in enumerate(log_FeHs):
        for i_mass, M_P in enumerate(masses):
            file_name = data_dir + "thermal_sequence_CMF_" + "{:4.2f}".format(CMF) +\
                     "_logFeH_" + "{:4.2f}".format(logFeH) + "_mass_" + "{:4.2f}".format(M_P) + ".dat"
            # Read file
            data = pd.read_csv(file_name, sep=r'\s+', header=0)
            rtot = data['Rtot_earth']
            rbulk = data['Rbulk_earth']
            age = data['Age_Gyrs']
            tsurf = data['Tsurf_K']
            mtot = data['Mtot_earth']
            zplanet = data['Zplanet']
            zenv = data['Zenv']
            # Fill data set
            Rjup = exo_const.r_j_e * cte.constants.r_e
            data_set_Rtot[i_cmf, i_FeH, i_mass, :] = rtot/Rjup
            data_set_Rbulk[i_cmf, i_FeH, i_mass, :] = rbulk/Rjup
            data_set_age[i_cmf, i_FeH, i_mass, :] = age
            data_set_Tsurf[i_cmf, i_FeH, i_mass, :] = tsurf
            data_set_Mtot[i_cmf, i_FeH, i_mass, :] = mtot/M_jup
            data_set_Zplanet[i_cmf, i_FeH, i_mass, :] = zplanet
            data_set_Zenv[i_cmf, i_FeH, i_mass, :] = zenv
# End of loop, now attach dimensions to grid data sets
## Total radius (Jupiter units)
f['Rtot'].dims[0].attach_scale(f['CMF'])
f['Rtot'].dims[1].attach_scale(f['log_FeH'])
f['Rtot'].dims[2].attach_scale(f['mass'])
f['Rtot'].dims[3].attach_scale(f['Tint'])
## Interior radius
f['Rbulk'].dims[0].attach_scale(f['CMF'])
f['Rbulk'].dims[1].attach_scale(f['log_FeH'])
f['Rbulk'].dims[2].attach_scale(f['mass'])
f['Rbulk'].dims[3].attach_scale(f['Tint'])
## Age (Gyrs)
f['age'].dims[0].attach_scale(f['CMF'])
f['age'].dims[1].attach_scale(f['log_FeH'])
f['age'].dims[2].attach_scale(f['mass'])
f['age'].dims[3].attach_scale(f['Tint'])
## Surface temperature (K)
f['Tsurf'].dims[0].attach_scale(f['CMF'])
f['Tsurf'].dims[1].attach_scale(f['log_FeH'])
f['Tsurf'].dims[2].attach_scale(f['mass'])
f['Tsurf'].dims[3].attach_scale(f['Tint'])
## Total mass (Jupiter units)
f['Mtot'].dims[0].attach_scale(f['CMF'])
f['Mtot'].dims[1].attach_scale(f['log_FeH'])
f['Mtot'].dims[2].attach_scale(f['mass'])
f['Mtot'].dims[3].attach_scale(f['Tint'])
## Total metal mass fraction
f['Zplanet'].dims[0].attach_scale(f['CMF'])
f['Zplanet'].dims[1].attach_scale(f['log_FeH'])
f['Zplanet'].dims[2].attach_scale(f['mass'])
f['Zplanet'].dims[3].attach_scale(f['Tint'])
## Envelope metal mass fraction
f['Zenv'].dims[0].attach_scale(f['CMF'])
f['Zenv'].dims[1].attach_scale(f['log_FeH'])
f['Zenv'].dims[2].attach_scale(f['mass'])
f['Zenv'].dims[3].attach_scale(f['Tint'])
# Close file
f.close()