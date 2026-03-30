# Everything to do with the main galaxy

import ytree
import yt
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from standard_funcs import load_ds
from standard_funcs import load_main_halo
from standard_funcs import find_subhalos

simnr = 2

ds = load_ds(simnr)

sp, Lhat = load_main_halo(simnr, ds)

sub_pos, sub_rvir = find_subhalos(simnr, ds)

for i in range(len(sub_pos)):
    sp -= ds.sphere(sub_pos[i], .1*sub_rvir[i])

#print(f"center: {center}, radius: {radius}")

'''
# SFR stuff

# Find when all the stars were formed and with what masses
t_birth = sp['star', "particle_birth_time"]
t_birth_Gyr = ds.arr(t_birth, 'code_time').to('Gyr')
mass = sp['star', "particle_mass"].to("Msun")

# Create a histogram of the formation times
nbins = 2000
bins = np.linspace(t_birth_Gyr.min(), t_birth_Gyr.max(), nbins)

# Define the SFR as the total mass of stars formed in each time bin divided by the width of the bin
sfr, edges = np.histogram(t_birth_Gyr, bins=bins, weights=mass)
dt = np.diff(edges)  # Gyr
sfr /= dt * 1e9 # Msun / yr

df = pd.DataFrame(
    {"Age [Gyr]": edges[:-1], 
     "SFR [Msun/yr]": sfr})
df.to_csv(f"sfr_FB{simnr}.csv")

# Plot it
fig, ax = plt.subplots(figsize=(10, 6))
ax.plot(edges[:-1], sfr)
ax.set_xlabel("Time [Gyr]")
ax.set_ylabel("SFR [Msun/Gyr]")
ax.set_title(f"Star Formation History FB{simnr}")
fig.savefig(f"sfr_history_FB{simnr}.png")
'''
'''
# An attempt at burstiness

# Number of coarse bins for burstiness
n_coarse = 50

# Coarse time bins
t_min, t_max = edges[0], edges[-1]
coarse_bins = np.linspace(t_min, t_max, n_coarse + 1)

burstiness_mean = []
burstiness_std = []
coarse_centers = 0.5 * (coarse_bins[:-1] + coarse_bins[1:])

# Loop over coarse bins
for i in range(n_coarse):
    t_lo = coarse_bins[i]
    t_hi = coarse_bins[i+1]

    # Mask fine SFR bins that fall inside this coarse bin
    mask = (edges[:-1] >= t_lo) & (edges[:-1] < t_hi)
    sfr_subset = sfr[mask]

    if len(sfr_subset) > 0:
        burstiness_mean.append(np.mean(sfr_subset))
        burstiness_std.append(np.std(sfr_subset))
    else:
        burstiness_mean.append(np.nan)
        burstiness_std.append(np.nan)

burstiness_mean = np.array(burstiness_mean)
burstiness_std = np.array(burstiness_std)

# Burtiness parameter as defined in ARCHITECTS 1
B = (burstiness_std / burstiness_mean - 1)/(burstiness_std / burstiness_mean + 1)

fig, ax = plt.subplots(figsize=(10, 6))
ax.plot(coarse_centers, B)
ax.set_xlabel("Time [Gyr]")
ax.set_ylabel("Burstiness Parameter")
ax.set_title(f"Burstiness over time for FB{simnr}")
fig.savefig(f"burstiness_FB{simnr}.png")

'''
# Age gradient

# Formationtime since simulation start
t_birth = sp['star', "particle_birth_time"]
t_birth_Gyr = ds.arr(t_birth, 'code_time').to('Gyr')
# Age at current time
age = ds.current_time.to('Gyr')- t_birth_Gyr

dist = sp['star', "particle_position"].to('kpc') - sp.center
r = np.sqrt((dist**2).sum(axis=1))

df = pd.DataFrame(
    {"distance [kpc]": r, 
     "Age [Gyr]": age})
df.to_csv(f"age_grad_FB{simnr}.csv")

# python3 main_galaxy.py

