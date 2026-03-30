# Everything to do with the main galaxy disk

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

sp, Lhat = load_main_halo(simnr, ds)
center = sp.center

sub_pos, sub_rvir = find_subhalos(simnr, ds)

subhalos = []
for i in range(len(sub_pos)):
    subhalo = ds.sphere(sub_pos[i], .1*sub_rvir[i])

galaxy_radius = yt.YTQuantity(8, 'kpc') 
galaxy_thickness = yt.YTQuantity(2, 'kpc')


disk_thickness_list = np.linspace(0.1*galaxy_radius, 5*galaxy_radius, 50)
disk_radius_list = np.linspace(0.1*galaxy_radius, 5*galaxy_radius, 50)


thick_disk_list = []
for i in tqdm(range(len(disk_thickness_list)), desc="Creating thick disks"):
    if i == 0:
        # innermost shell is just the core
        disk = ds.disk(center, Lhat, galaxy_radius, disk_thickness_list[i])
    else:
        # for all others we take shells of larger and larger radii
        z_inner = disk_thickness_list[i-1]
        z_outer = disk_thickness_list[i]
        disk = ds.disk(center, Lhat, galaxy_radius, z_outer) - ds.disk(center, Lhat, galaxy_radius, z_inner)

    for subhalo in subhalos:
        disk -= subhalo
    thick_disk_list.append(disk)



gas_densities = []
star_densities = []

for disk in tqdm(thick_disk_list, desc="Processing thick disks"):
    # Mean gas density in the disk
    gas_densities.append(float(disk['gas', 'density'].mean()))

    # Mean stellar density in the disk
    volume = disk.quantities.total_quantity(('gas', 'cell_volume')).to("kpc**3")
    star_densities.append(float(disk['star', 'particle_mass'].to("Msun").sum()/volume))

df = pd.DataFrame({
    'disk_thickness [kpc]': disk_thickness_list,
    'gas_density [g/cm^3]': gas_densities,
    'star_density [Msun/kpc^3]': star_densities
})
df.to_csv(f"thick_disk_data_FB{simnr}.csv")


wide_disk_list = []
for i in tqdm(range(len(disk_radius_list)), desc="Creating wide disks"):
    if i == 0:
        # innermost shell is just the core
        disk = ds.disk(center, Lhat, disk_radius_list[i], galaxy_thickness)
    else:
        # for all others we take shells of larger and larger radii
        r_inner = disk_radius_list[i-1]
        r_outer = disk_radius_list[i]
        disk = ds.disk(center, Lhat, r_outer, galaxy_thickness) - ds.disk(center, Lhat, r_inner, galaxy_thickness)

    for subhalo in subhalos:
        disk -= subhalo

    wide_disk_list.append(disk)



gas_densities = []
star_densities = []

for disk in tqdm(wide_disk_list, desc="Processing wide disks"):
    volume = disk.quantities.total_quantity(('gas', 'cell_volume'))
    if volume > 0:
        # Mean gas density in the disk
        gas_densities.append(float(disk['gas', 'density'].mean()))
        volume = volume.to('kpc**3')
    else:
        gas_densities.append(yt.YTQuantity(0, 'g/cm**3'))
        volume = yt.YTQuantity(0, 'kpc**3')

    star_densities.append(float(disk['star', 'particle_mass'].to("Msun").sum()/volume))

df = pd.DataFrame({
    'disk_radius [kpc]': disk_radius_list,
    'gas_density [g/cm^3]': gas_densities,
    'star_density [Msun/kpc^3]': star_densities
})
df.to_csv(f"wide_disk_data_FB{simnr}.csv")

# python3 Disk_analysis.py