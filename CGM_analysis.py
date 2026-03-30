# Everything to do with the CGM

import ytree
import yt
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from standard_funcs import load_ds
from standard_funcs import load_main_halo
from standard_funcs import find_subhalos
from tqdm import tqdm

simnr = 1

ds = load_ds(simnr)

main_halo, Lhat = load_main_halo(simnr, ds)

sub_pos, sub_rvir = find_subhalos(simnr, ds)

galaxy_rvir = yt.YTQuantity(206, 'kpc')

# Defining all shells from 0.1 Rvir to 1.5 Rvir
shell_radii = np.linspace(0.1*galaxy_rvir, 1.5*galaxy_rvir, 50)

shell_list = []
for i in tqdm(range(len(shell_radii)), desc="Creating shells"):
    if i == 0:
        # innermost shell is just the core
        shell = ds.sphere(main_halo.center, shell_radii[i])
    else:
        # for all others we take shells of larger and larger radii
        r_inner = shell_radii[i-1]
        r_outer = shell_radii[i]
        shell = ds.sphere(main_halo.center, r_outer) - ds.sphere(main_halo.center, r_inner)
    
    for i in range(len(sub_pos)):
        shell -= ds.sphere(sub_pos[i], .1*sub_rvir[i])

    shell_list.append(shell)

gas_densities = []
gas_Fe = []
gas_temperatures = []
DM_density = []

for sp in tqdm(shell_list, desc="Processing shells"):
    # We find the average values of gas density, Fe abundance and temperature in each shell and save them in a list
    #gas_densities.append(float(sp['gas', 'density'].mean()))
    #gas_Fe.append(float(sp['io', 'particle_metal_Fe'].mean()))
    #gas_temperatures.append(float(sp['gas', 'temperature'].mean()))
    volume = sp.quantities.total_quantity(('gas', 'cell_volume'))
    DM_density.append(float(sp['DM', 'particle_mass'].to("Msun").sum()/volume))

shell_radii_vals = [float(r.to('kpc')) for r in shell_radii]

'''
# Saving to file
df = pd.DataFrame({
    'radius [kpc]': shell_radii_vals,
    'gas_density [g/cm^3]': gas_densities,
    'gas_Fe [Z/Zsun]': gas_Fe,
    'gas_temperature [K]': gas_temperatures
})
df.to_csv(f"CGM_profiles_FB{simnr}.csv")
'''
# Saving to file
df = pd.DataFrame({
    'radius [kpc]': shell_radii_vals,
    'DM_density [Msun/kpc^3]': DM_density
})
df.to_csv(f"CGM_DM_FB{simnr}.csv")

'''
# Plotting the profiles (could be improved)
plt.step(shell_radii/main_halo.radius, gas_densities)
plt.xlabel('Radius [Rvir]')
plt.ylabel('Mean Gas Density [g/cm^3]')
plt.yscale('log')
plt.title(f"Gas Density Profile for FB{simnr}")
plt.savefig(f"gas_density_profile_FB{simnr}.png")

plt.figure()
plt.step(shell_radii/main_halo.radius, gas_Fe)
plt.xlabel('Radius [Rvir]')
plt.ylabel('Mean Gas Fe Abundance [Z/Zsun]')
plt.yscale('log')
plt.title(f"Gas Fe Abundance Profile for FB{simnr}")
plt.savefig(f"gas_Fe_profile_FB{simnr}.png")

plt.figure()
plt.step(shell_radii/main_halo.radius, gas_temperatures)
plt.xlabel('Radius [Rvir]')
plt.ylabel('Mean Gas Temperature [K]')
plt.yscale('log')
plt.title(f"Gas Temperature Profile for FB{simnr}")
plt.savefig(f"gas_temperature_profile_FB{simnr}.png")

'''

# python3 CGM_analysis.py