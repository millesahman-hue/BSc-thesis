# These are all standard functions I use in all scripts

# Everything to do with the main galaxy

import ytree
import yt
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

def load_ds(simnr):
    simnr = 2

    if simnr == 1:
        output = 63
    elif simnr == 2:
        output = 56
    elif simnr == '2_lr':
        output = 50
    elif simnr == 4:
        output = 50

    ds = yt.load(f"/data3/santi/HARKONENS/hydro_z3/FB{simnr}/output_000{output}")

    return ds

def load_main_halo(simnr, ds, zoom=1):

    if simnr == 1:
        # From ROCKSTAR
        #center = ds.arr([10735.04978616, 11392.10411724, 11007.99737103], 'kpc')
        radius = zoom*yt.YTQuantity(206.2151336669922, 'kpc')

        # Manual correction for mismatched halo
        #correction = ds.arr([1.8, .9, .6], 'kpc')
        #center += correction

        # From min_potential
        center = ds.arr([10736.819062268998, 11392.897374494652, 11008.68862642936], 'kpc')
        Lhat = np.array([ 0.59539956, -0.80186235,  0.05016116])
    elif simnr == 2:
        # From Rockstar
        #center = ds.arr([10735.04978616, 11392.10411724, 11007.99737103], 'kpc')
        radius = zoom*yt.YTQuantity(206.2151336669922, 'kpc')

        # From potential min
        center = ds.arr([10735.057588076786, 11392.104117243147, 11007.99997166608,], 'kpc')
        Lhat = np.array([ 0.61324916, -0.78576759,  0.08059015])
    elif simnr == '2_lr': 
        # From Rockstar
        #center = ds.arr([10947.21975509, 11633.89064601, 11237.6711617 ], 'kpc')
        radius = zoom*yt.YTQuantity(207.15281677246094, 'kpc')

        # From potential min
        center = ds.arr([10947.272707752982, 11633.89467334333, 11237.681701361564], 'kpc')
        Lhat = np.array([ 0.31112633, -0.94931118,  0.0448184 ])
    else:
        # From ROCKSTAR
        #center = ds.arr([10734.25689901, 11391.33255941, 11007.28554266], 'kpc')
        radius = zoom*yt.YTQuantity(205.04302978515625, 'kpc')

        # From potential min
        center = ds.arr([10734.158004099343, 11391.35665860234, 11007.406512385214,], 'kpc')
        Lhat = np.array([ 0.25179369, -0.95382761,  0.16374622])

    sp = ds.sphere(center, radius)

    return sp, Lhat

def find_subhalos(simnr, ds, nr = 20):

    treenr = simnr

    # As tree does not exist for simnr 1
    if treenr == 1:
        treenr = 2
    
    trees = ytree.load(f"/data3/santi/HARKONENS/hydro_z3/Rockstar/FBx{treenr}/rockstar_halos/trees/tree_0_0_0.dat")
    z = ds.current_redshift

    # Load all halos closest to z=3 (2.99 < z < 3.01)
    halos = list(trees.select_halos(f"(tree['forest', 'redshift'] < {z+0.02}) & (tree['forest', 'redshift'] > {z-0.02})"))

    # IDs for the largest halo in each simulation
    if treenr == 1:
        largest_id = 0
    elif treenr == 2:
        largest_id = 4463307
    elif treenr == '2_lr':
        largest_id = 206307
    elif treenr == 4:
        largest_id = 3814277

    halos_pid = np.array([halo['pid'] for halo in halos])
    halos_pos = np.array([halo['position'] for halo in halos])
    halos_rvir = np.array([halo['virial_radius'] for halo in halos])
    halos_mvir = np.array([halo['mass'] for halo in halos])

    subhalos = halos_pid == largest_id
    sub_pos  = halos_pos[subhalos]
    sub_rvir = halos_rvir[subhalos]
    sub_mvir = halos_mvir[subhalos]

    sub_pos_kpc = sub_pos * ds.domain_width.to('kpc')
    sub_rvir_kpc = yt.YTQuantity(1, 'kpc') * sub_rvir

    # Sort by mass
    order = np.argsort(sub_mvir)[::-1]
    mass_sorted = sub_mvir[order]

    sub_pos_kpc = sub_pos_kpc[order]
    sub_rvir_kpc = sub_rvir_kpc[order]

    return sub_pos_kpc[:nr], sub_rvir_kpc[:nr]
