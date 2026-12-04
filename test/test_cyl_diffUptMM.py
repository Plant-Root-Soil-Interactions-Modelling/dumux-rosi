from rosi.rosi_richardsnc_cyl import RichardsNCCylFoam, RichardsNCCylFoamAna  # C++ part (Dumux binding)
from rosi.rosi_richardsnc_cylMol import RichardsNCCylFoamMol, RichardsNCCylFoamMolAna
from rosi.richards import RichardsWrapper  # Python part

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import os
from mpi4py import MPI; comm = MPI.COMM_WORLD; rank = comm.Get_rank()
import unittest
import time
""" 
Cylindrical 1D model, diffusion only (DuMux), Michaelis Menten

everything scripted, no input file needed, also works parallel with mpiexec
"""
def doSimulation(doMole = False, doAna= False):

    if doMole:
        if doAna:
            s = RichardsWrapper(RichardsNCCylFoamMolAna())
        else:
            s = RichardsWrapper(RichardsNCCylFoamMol())
    else:
        if doAna:
            s = RichardsWrapper(RichardsNCCylFoamAna())
        else:
            s = RichardsWrapper(RichardsNCCylFoam())


    s.initialize()

    loam = [0.045, 0.43, 0.04, 1.6, 50]
    molarMass = 6.2e-2 * 1000
    a_in = 0.02
    a_out = 0.6
    s.createGrid([a_in], [a_out], [100])  # [cm]

    s.setHomogeneousIC(-100.)  # cm pressure head
    s.setOuterBC("noflux")  #  [cm/day]
    s.setInnerBC("noflux")  #  [cm/day]

    s.setParameter("Component.MolarMass", s.dumux_str(molarMass/1000.))  # TODO no idea, where this is neeeded, i don't want to use moles ever
    s.setParameter("Component.LiquidDiffusionCoefficient", "1.e-9")

    s.setParameter("Newton.EnableAbsoluteResidualCriterion", "True")
    s.setParameter("Newton.MaxAbsoluteResidual", "1.e-10")
    s.setParameter("Newton.SatisfyResidualAndShiftCriterion", "True")
    s.setParameter("Newton.EnableChop", "True")
    s.setParameter("Flux.UpwindWeight", "1")  # |\label{l63:MM_end}|
    s.setParameter("liquidPhase.constantDensity", "True") 

    if doMole: # [g / cm3 soil] / [cm3 water/cm3 soil] / [g/mol] /   [mol wat/cm3 wat] 
        # [g / cm3 soil] * [cm3 soil / cm3 water] * [mol/g] * [cm3 wat / mol wat] 
        # [mol/mol wat] 
        nitrate_initial_values = 0.01 / molarMass / s.molarDensityWat 
    else: # g / mL or g/g water
        nitrate_initial_values = 0.01 
        
    # step-wise function, ascending order  # |\label{l63:ic_end}|
    s.setICZ_solute([ nitrate_initial_values,nitrate_initial_values], [a_in, a_out])  # ascending order...

    # s.setParameter("Soil.IC.C", "0.01")  # g/g or mol/mol  # TODO specialised setter?
    s.setParameter("Component.BufferPower", "140")  # buffer power = \rho * Kd [1]

    if doMole:
        rs_uptake_Vmax = 3.26e-6 * 24 * 3600 * 1.e4 /molarMass # (mol cm-2 day-1), Roose and Kirk (2009) # |\label{l63:MM_start}|
        rs_uptake_km = 5.8e-3 * 1.e4 /molarMass # (mol cm-3), Roose and Kirk (2009)
    else:
        rs_uptake_Vmax = 3.26e-6 * 24 * 3600 * 1.e4 # (g cm-2 day-1), Roose and Kirk (2009) # |\label{l63:MM_start}|
        rs_uptake_km = 5.8e-3 * 1.e4  # (g cm-3), Roose and Kirk (2009)
        
    s.setParameter("Soil.BC.Bot.SType", s.dumux_str(8)) #s.setInnerBC_solute(8)  # Michaelis Menten uptake
    # s.setParameter("Soil.BC.Bot.CValue", s.dumux_str(-rs_uptake_Vmax*0))

    s.setParameter("RootSystem.Uptake.Vmax", s.dumux_str(rs_uptake_Vmax))  # active uptake parameters
    s.setParameter("RootSystem.Uptake.Km", s.dumux_str(rs_uptake_km))

    s.setParameter("Component.BufferPower", "140") 
    s.setVGParameters([loam])
    s.initializeProblem()
    s.setCriticalPressure(-15000)  # cm pressure head

    if rank == 0:
        print(s)  # TODO make super nice


    times = [0., 10., 20]  # days
    s.ddt = 1.e-5

    col = ["r*", "b*", "g*", "c*", "m*", "y*", ]
    xs = []
    ys = []
    cmin = 0.0  # |\label{l63:param_end}|

    points = s.getDofCoordinates()
    x = s.getSolutionHead()
    
    if doMole:
        y = np.array(s.getConcentration(1)) * molarMass
    else:
        y = np.array(s.getConcentration(1))  # g/cm3 
    xs.append(x)
    ys.append(y)

    for i, dt in enumerate(np.diff(times)):

        if rank == 0:
            print("*****", "external time step", dt, " d, simulation time", s.simTime, "d, internal time step", s.ddt, "d")

        start = time.perf_counter() 
        s.solve(dt)
        elapsed = time.perf_counter() - start
        print(f"Took {elapsed:.3f} seconds")

        x = s.getSolutionHead()
        if doMole:
            y = np.array(s.getConcentration(1)) * molarMass
        else:
            y = np.array(s.getConcentration(1))  # g/cm3 
        xs.append(x)
        ys.append(y)
    return points, xs, ys

points, xs, y_mole      = doSimulation(doMole = True)
points, xs, y_moleAna   = doSimulation(doMole = True,  doAna = True)
points, xs, y_weight    = doSimulation(doMole = False)
points, xs, y_weightAna = doSimulation(doMole = False, doAna = True)

data = np.loadtxt("data/comsol_c_diffUptMM.txt", skiprows = 8, delimiter = ',')
z_comsol = data[:, 0] + 0.02
comsol_cols = [1, 2, -1]                      # 0, 10, 20 days

times  = [0, 10, 20]
colors = ["tab:blue", "tab:orange", "tab:green"]   # color = time

def plot_panel(ax, y_mol, y_w):
    for i, (t, c) in enumerate(zip(times, colors)):
        # COMSOL: wide transparent band underneath
        ax.plot(z_comsol, data[:, comsol_cols[i]], "-", color = c, lw = 5, alpha = 0.3)
        # dumux Mol: large hollow circles
        ax.plot(points, y_mol[i], "o", color = c, mfc = "none", ms = 8, mew = 1.5,
                markevery = (0, 2))
        # dumux (mass fraction): small crosses, offset markers
        ax.plot(points, y_w[i], "x", color = c, ms = 6, mew = 1.5,
                markevery = (1, 2))
    ax.set_xlabel('distance from the root axis (cm)')

fig, (ax1, ax2) = plt.subplots(1, 2, figsize = (13, 5), sharey = True)

plot_panel(ax1, y_mole,    y_weight)
plot_panel(ax2, y_moleAna, y_weightAna)

ax1.set_ylabel('solute concentration (g/cm3)')
ax1.set_title('numeric differentiation')
ax2.set_title('semi-analytic differentiation')

time_handles = [Line2D([], [], color = c, lw = 3, label = f"{t} days")
                for t, c in zip(times, colors)]
method_handles = [
    Line2D([], [], color = "gray", lw = 5, alpha = 0.3, label = "COMSOL"),
    Line2D([], [], color = "gray", marker = "o", mfc = "none", ms = 8, ls = "none",
           label = "dumux Mol"),
    Line2D([], [], color = "gray", marker = "x", ms = 6, ls = "none",
           label = "dumux"),
]
leg1 = ax2.legend(handles = time_handles,   title = "time",   loc = "upper right")
ax2.add_artist(leg1)
ax2.legend(handles = method_handles, title = "method", loc = "center right")

plt.tight_layout()
plt.show()
        