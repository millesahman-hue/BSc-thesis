import numpy as np
import yt
import ytree
import matplotlib.pyplot as plt
import pandas as pd
from tqdm import tqdm

yt.enable_parallelism()

def load_yt_dataset(simnr = 2):

    # Find what outputfile corresponds to the sim nr.
    if simnr == 1:
        output = 63
    elif simnr == 2:
        output = 56
    elif simnr == 3:
        output = 50
    elif simnr == 4:
        output = 50

    if simnr == 3:
        simnr = '2_lr'
    
    # Find the actual filename
    filename =  f"/data3/santi/HARKONENS/hydro_z3/FB{simnr}/output_000{output}"

    # Attach it to the node for later use
    ds = yt.load(filename)
    return ds

def get_yt_sphere(node, ds):
    # this works if get_yt_dataset has been called first
    center = node["position"]
    radius = node["virial_radius"]

    # Attach to node for later use
    node.sphere = ds.sphere(center, radius)

def get_stellar_mass(node, ds, zoom = .2):
    center = node["position"]
    radius = zoom * node["virial_radius"]

    sp = ds.sphere(center, radius)

    # Sums the mass of all star particles in the sphere
    node.stellar_mass = sp['star','particle_mass'].sum().to("Msun")

def get_SFR_now(node):
    sp = node.sphere

    # Formationtime since simulation start
    t_birth = sp['star', "particle_birth_time"]
    t_birth_Gyr = ds.arr(t_birth, 'code_time').to('Gyr')
    # Age at current time
    age = ds.current_time.to('Gyr')- t_birth_Gyr

    # Filter out all stars younger than dt
    dt = yt.YTQuantity(200.0, "Myr")
    recent_stars = age.to("Myr") < dt
    star_mass = sp['star', "particle_mass"].to('Msun')

    # Define SFR as the total mass of recently formed stars divided by dt
    # This becomes an average of the SFR over the last dt years
    SFR_now = star_mass[recent_stars].sum() / dt
    node.SFR_now = SFR_now.to("Msun/yr")

    if SFR_now > 0:
        node.has_SFR = True
    else:
        node.has_SFR = False

def get_R_SFR_90(node, ds):
    if node.has_SFR == False:
        node.R_SFR_90 = 0
        return

    sp = node.sphere
    center = sp.center

    # Formationtime since simulation start
    t_birth = sp['star', "particle_birth_time"]
    t_birth_Gyr = ds.arr(t_birth, 'code_time').to('Gyr')
    # Age at current time
    age = ds.current_time.to('Gyr')- t_birth_Gyr

    # Filter out all stars younger than dt
    dt = yt.YTQuantity(200.0, "Myr")
    recent_stars = age.to("Myr") < dt

    pos = sp['star', 'particle_position'][recent_stars]
    masses = sp['star', "particle_mass"][recent_stars].to('Msun')
    

    # Radii from halo center
    r = np.sqrt(((pos - center)**2).sum(axis=1)).to("kpc")

    # Sort by radius
    order      = np.argsort(r)
    r_sorted   = r[order]
    mass_sorted = masses[order]

    # Cumulative SFR fraction
    cumulative = np.cumsum(mass_sorted)
    cumulative /= cumulative[-1]

    # R90: smallest radius enclosing 90% of SFR
    idx = np.searchsorted(cumulative, 0.90)
    R90 = r_sorted[idx]

    if R90 < yt.YTQuantity(90, "pc"):
        R90 = yt.YTQuantity(0.0, "kpc")
        node.R_SFR_90 = R90
        node.has_SFR = False
        return

    node.R_SFR_90 = R90

    # this works if get_yt_dataset has been called first
    center = node["position"]

    # Attach to node for later use
    node.sp90 = ds.sphere(center, R90)

def get_surface_density(node):
    if node.has_SFR == False:
        node.surface_density = 0
        return
    
    sp90 = node.sp90
    r = node.R_SFR_90

    # Total gas mass in the sphere
    gas_mass = sp90.quantities.total_quantity(("gas", "mass"))
    if gas_mass == 0:
        # To avoid edge cases
        node.surface_density = yt.YTQuantity(0.0, "Msun/pc**2")
        return
    
    # Assumes a disc geometry to compute the surface density
    sigma = gas_mass/np.pi/r**2

    # Attaches it to the node for later use
    node.surface_density = sigma.to("Msun/pc**2")


def get_Sigma_SFR(node):
    if node.has_SFR == False:
        node.Sigma_SFR = 0
        return
    
    # SFR surface density
    SFR_now_90 = .9*node.SFR_now
    r = node.R_SFR_90.to("kpc")
    Sigma_SFR = SFR_now_90/(np.pi*r**2)
    node.Sigma_SFR = Sigma_SFR.to("Msun/yr/kpc**2")

def get_distance_to_main_halo(node, a):
    if node['upid'] == -1:
        node.distance_to_main_halo = None
        return

    parent_id = node['upid']
    parent = None

    for halo in node.root['tree']:
        if halo['id'] == parent_id:
            parent = halo
            break

    if parent is None:
        node.distance_to_main_halo = None
        return

    parent_pos = parent['position']
    node_pos = node['position']

    r = np.sqrt(((node_pos - parent_pos)**2).sum())
    r_per_rvir = r / parent['virial_radius']
    node.distance_to_main_halo = float(r_per_rvir)

def get_distance_to_main_halo_by_index(node, root_index):
    if node['upid'] == -1:
        node.distance_to_main_halo = None
        return

    parent_id = node['upid']
    parent = root_index.get(parent_id, None)

    if parent is None:
        node.distance_to_main_halo = None
        return

    parent_pos = parent['position']
    node_pos = node['position']

    r = np.sqrt(((node_pos - parent_pos)**2).sum())
    r_per_rvir = r / parent['virial_radius']
    node.distance_to_main_halo = float(r_per_rvir)


def Ken_Schmidt_recipe(pipeline, ds):
    pipeline.add_operation(get_yt_sphere, ds)
    pipeline.add_operation(get_SFR_now)
    pipeline.add_operation(get_R_SFR_90, ds)
    pipeline.add_operation(get_surface_density)
    pipeline.add_operation(get_Sigma_SFR)

def SMHM_recipe(pipeline, ds, halo_index):
    pipeline.add_operation(get_stellar_mass, ds)
    pipeline.add_operation(get_distance_to_main_halo_by_index, halo_index)

    
# Buidling the actual pipeline

# Choosing the simulation number to analyze. Can be 1, 2 or 4 (1 is a bit broken)
simnr = 4
treenr = simnr

# Loading the dataset
ds = load_yt_dataset(simnr)

# As tree does not exist for simnr 1
if treenr == 1:
    treenr = 2
elif treenr == 3:
    treenr = '2_lr'

a = ytree.load(f"/data3/santi/HARKONENS/hydro_z3/Rockstar/FBx{treenr}/rockstar_halos/trees/tree_0_0_0.dat")

z = ds.current_redshift

# Load all halos closest to z=3 (2.99 < z < 3.01)
halos = list(a.select_halos(
    f"(tree['forest', 'redshift'] < {z+0.01}) & "
    f"(tree['forest', 'redshift'] > {z-0.01})"
))

'''
# Load all halos closest to z=3 (2.99 < z < 3.01)
parent_halos = list(a.select_halos(
    f"(tree['forest', 'redshift'] < {z+0.01}) & "
    f"(tree['forest', 'redshift'] > {z-0.01}) & "
    f"(tree['forest', 'upid'] == -1)"
))

subhalos = halos - parent_halos
'''

halo_index = {halo['id']: halo for halo in halos}

ap = ytree.AnalysisPipeline()
#ap.add_recipe(Ken_Schmidt_recipe, ds)
ap.add_recipe(SMHM_recipe, ds, halo_index)

#halos = halos[100:200] # Testing

for node in tqdm(halos, desc="Processing nodes"):
    ap.process_target(node)


#age_gradient = [node['age_gradient'] for node in halos]
#surface_density = [float(node.surface_density) for node in halos]
#sigma_sfr = [float(node.Sigma_SFR) for node in halos]
#r90 = [float(node.R_SFR_90) for node in halos]
stellar_mass = [float(node.stellar_mass) for node in halos]
halo_mass = [float(node['mass'].to('Msun')) for node in halos]
halo_id = [node['id'] for node in halos]
halo_parent_id = [node['upid'] for node in halos]
halo_parent_distance = [node.distance_to_main_halo for node in halos]

if simnr == 3:
    simnr = '2_lr'

# Save the Kennicutt-Schmidt relation to a CSV file
#df = pd.DataFrame(
#    {"Surface Density (Msun/pc^2)": surface_density, 
#     "SFR Surface Density (Msun/yr/kpc^2)": sigma_sfr,
#     "90% of SFR radius (kpc)": r90})
#f.to_csv(f"Kennicutt_Schmidt_FB{simnr}.csv")

df = pd.DataFrame(
    {'Stellar Mass (Msun)': stellar_mass, 
     'Halo Mass (Msun)': halo_mass,
     'Id': halo_id,
     'Distance to Main Halo (Rvir)': halo_parent_distance,
     'Parent Id': halo_parent_id})

df.to_csv(f"SMHM_FB{simnr}.csv")

# mpirun -np 16 python3 analysispipeline.py
# python3 analysispipeline.py

