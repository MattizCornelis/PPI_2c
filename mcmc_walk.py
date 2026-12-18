# import modules
import numpy as np
import h5py
from scipy.interpolate import RegularGridInterpolator
import matplotlib.pyplot as plt
import emcee
import exoplanet as exo
import gastli.constants as cte
# Load data
data_dir = "data/mcmc/"
fig_dir = "figures/mcmc/"
file_name = "my_forward_model_grid.hdf5"
file = h5py.File(f"{data_dir}{file_name}", "r")
exo_const = exo.ExoplanetConstants()
M_jup = 317.83 # fact sheet
## datasets
data_set_Rtot = file['Rtot'][()]
data_set_Rbulk = file['Rbulk'][()]
data_set_age = file['age'][()]
data_set_Tsurf = file['Tsurf'][()]
data_set_Mtot = file['Mtot'][()]
data_set_Zplanet = file['Zplanet'][()]
data_set_Zenv = file['Zenv'][()]
## arrays
CMFs = file['CMF'][()]
logFeHs = file['log_FeH'][()]
masses = file['mass'][()]
Tints = file['Tint'][()]
# Create functions for interpolation
rtot = RegularGridInterpolator((CMFs,logFeHs,masses,Tints), data_set_Rtot, bounds_error=False, fill_value=None)
rbulk = RegularGridInterpolator((CMFs,logFeHs,masses,Tints), data_set_Rbulk, bounds_error=False, fill_value=None)
age = RegularGridInterpolator((CMFs,logFeHs,masses,Tints), data_set_age, bounds_error=False, fill_value=None)
tsurf = RegularGridInterpolator((CMFs,logFeHs,masses,Tints), data_set_Tsurf, bounds_error=False, fill_value=None)
mtot = RegularGridInterpolator((CMFs,logFeHs,masses,Tints), data_set_Mtot, bounds_error=False, fill_value=None)
zplanet = RegularGridInterpolator((CMFs,logFeHs,masses,Tints), data_set_Zplanet, bounds_error=False, fill_value=None)
zenv = RegularGridInterpolator((CMFs,logFeHs,masses,Tints), data_set_Zenv, bounds_error=False, fill_value=None)
# Forward model function
def forward_model(CMF, logFeH, bulk_mass, Tint_mod):
    '''
    Forward model
    '''
    pts = np.zeros((1, 4))
    pts[:, 0] = CMF
    pts[:, 1] = logFeH
    pts[:, 2] = bulk_mass
    pts[:, 3] = Tint_mod
    model_R = rtot(pts)
    R_mod = model_R[0]
    model_Mtot = mtot(pts)
    Mtot_mod = model_Mtot[0]
    model_age = age(pts)
    age_mod = model_age[0]
    return R_mod, Mtot_mod, age_mod
# Example of use
output_forward = forward_model(0.1, 0., 0.74, 70.)
print(output_forward)
# Log-likelihood
## Mass, radius and age: mean and uncertainties
mean_mass = 1.08 # m_jup
e_M_minus = 0.06
e_M_plus = 0.06
age_planet = 6.0 # Gyr
e_age_minus = 4.
e_age_plus = 4.
mean_rad = 1.03 # r_jup
e_rad_minus = 0.03
e_rad_plus = 0.03
x = np.asarray([])
y = np.asarray([mean_mass,mean_rad,age_planet])
yerr = np.asarray([e_M_plus,e_M_minus,e_rad_plus,e_rad_minus,e_age_plus,e_age_minus])
'''
Format:
y = (Mp,Rp,age)
yerr = (Mp_e+,Mp_e-,Rp_e+,Rp_e-,age_e+,age_e-)
'''
## Function
def log_likelihood(theta, x, y, yerr):
    CMF_mod, log_FeH_mod, mass_mod, Tint_mod = theta
    R_mod, Mtot_mod, age_mod  = forward_model(CMF_mod, log_FeH_mod, mass_mod, Tint_mod)
    Mdata = y[0]
    Rdata = y[1]
    age_data = y[2]
    sigma_Mplus = yerr[0]
    sigma_Mminus = yerr[1]
    sigma_Rplus = yerr[2]
    sigma_Rminus = yerr[3]
    sigma_age_plus = yerr[4]
    sigma_age_minus = yerr[5]
    if Mtot_mod > Mdata:
       sigma_M = sigma_Mplus
    else:
       sigma_M = sigma_Mminus
    if R_mod > Rdata:
       sigma_R = sigma_Rplus
    else:
       sigma_R = sigma_Rminus
    if age_mod > age_data:
       sigma_age = sigma_age_plus
    else:
       sigma_age = sigma_age_minus
    # Likelihood
    L = -0.5 * ( ((Mtot_mod - Mdata) / sigma_M) ** 2 + \
              ((R_mod - Rdata) / sigma_R) ** 2 + \
              ((age_mod - age_planet) / sigma_age)**2 )
    return L
# Example of use
theta_test = np.array([0.1, 0., 0.74, 70.])
a = log_likelihood(theta_test, x, y, yerr)
print(a)
# Priors
## Max and min limits
CMF_min = 0.01
CMF_max = 0.99
logFeH_min = -2.
logFeH_max = 1.
mass_min = 0.75 * exo_const.m / M_jup
mass_max = 1.25 * exo_const.m / M_jup
Tint_min = 50.
Tint_max = 349.
# Function
def log_prior(theta):
    CMF_mod, log_FeH_mod, mass_mod, Tint_mod = theta
    if min(CMFs) < CMF_mod < max(CMFs) and \
    min(logFeHs) < log_FeH_mod < max(logFeHs) and \
    min(masses) < mass_mod < max(masses) and \
    Tint_min < Tint_mod < Tint_max:
        return 0.0
    return -np.inf
# Probability function
def log_probability(theta, x, y, yerr):
 lp = log_prior(theta)
 if not np.isfinite(lp):
    return -np.inf
 return lp + log_likelihood(theta, x, y, yerr)
# Define walkers
nwlk = 32
pos = np.zeros((nwlk, 4))
pos[:,0] = np.random.uniform(CMF_min, CMF_max, nwlk)                   # CMF: uniform
pos[:,1] = np.random.uniform(logFeH_min, logFeH_max, nwlk)             # log(Fe/H): uniform
pos[:,2] = np.random.normal(mean_mass, max(e_M_plus,e_M_minus), nwlk)  # mass: uniform
pos[:,3] = np.random.uniform(Tint_min, Tint_max, nwlk)                 # Tint: log-uniform
nwalkers, ndim = pos.shape
# Define steps
nsteps = int(100000)

filename = f"{data_dir}mcmc_samples.h5"
backend = emcee.backends.HDFBackend(filename)
backend.reset(nwalkers, ndim)

# emcee main functions
sampler = emcee.EnsembleSampler(
nwalkers, ndim, log_probability, args=(x, y, yerr), backend=backend)
sampler.run_mcmc(pos, nsteps, progress=True)

fig, axes = plt.subplots(ndim, figsize=(10, 11), sharex=True)
samples = sampler.get_chain()
labels = ["CMF", "log(FeH) [x solar]", "Mass [MJup]", "Tint [K]"]
for i in range(ndim):
    ax = axes[i]
    ax.plot(samples[:, :, i], "k", alpha=0.3)
    ax.set_xlim(0, len(samples))
    ax.set_ylabel(labels[i])
    ax.yaxis.set_label_coords(-0.1, 0.5)
axes[-1].set_xlabel("step number")
fig.savefig(f'{fig_dir}emcee_convergence.pdf',bbox_inches='tight',format='pdf', dpi=1000)
plt.close(fig)

tau = sampler.get_autocorr_time()
print('tau = ', tau)

# Obtain input parameter samples
ndiscard = int(2 * max(tau))
nthin = int(max(tau)/2)
flat_samples = sampler.get_chain(discard=ndiscard, thin=nthin, flat=True)
n = flat_samples.shape[0]
CMF_sample = flat_samples[:, 0]
logFeH_sample = flat_samples[:, 1]
mass_sample = flat_samples[:, 2]
tint_sample = flat_samples[:, 3]
# Output parameter
## Initialise arrays
rtot_sample = np.zeros_like(CMF_sample)
mtot_sample = np.zeros_like(CMF_sample)
rbulk_sample = np.zeros_like(CMF_sample)
age_sample = np.zeros_like(CMF_sample)
tsurf_sample = np.zeros_like(CMF_sample)
zplanet_sample = np.zeros_like(CMF_sample)
zenv_sample = np.zeros_like(CMF_sample)
## Interpolate
pts = np.zeros((n, 4))
pts[:, 0] = CMF_sample
pts[:, 1] = logFeH_sample
pts[:, 2] = mass_sample
pts[:, 3] = tint_sample
rtot_sample = rtot(pts)
mtot_sample = mtot(pts)
rbulk_sample = rbulk(pts)
age_sample = age(pts)
tsurf_sample = tsurf(pts)
zplanet_sample = zplanet(pts)
zenv_sample = zenv(pts)
# Save all samples in output file
data = np.zeros((n,11))
data[:,0] = CMF_sample
data[:,1] = logFeH_sample
data[:,2] = mass_sample
data[:,3] = age_sample
data[:,4] = rtot_sample
data[:,5] = mtot_sample
data[:,6] = rbulk_sample
data[:,7] = tint_sample
data[:,8] = tsurf_sample
data[:,9] = zplanet_sample
data[:,10] = zenv_sample
np.savetxt(f'{data_dir}samples.dat', data,\
        header='CMF logFeH Mbulk[M_J] Age[Gyr] Rtot[R_J] Mtot[M_J] Rbulk[R_J] Tint[K] Tsurf[K] Zpl Zenv',\
        comments='',fmt='%1.4e')