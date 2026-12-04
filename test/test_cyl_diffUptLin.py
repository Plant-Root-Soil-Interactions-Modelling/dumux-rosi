from rosi.rosi_richardsnc_cyl import RichardsNCCylFoam, RichardsNCCylFoamAna  # C++ part (Dumux binding)
from rosi.rosi_richardsnc_cylMol import RichardsNCCylFoamMol
from rosi.richards import RichardsWrapper  # Python part

import matplotlib.pyplot as plt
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
        s = RichardsWrapper(RichardsNCCylFoamMol())
    else:
        s = RichardsWrapper(RichardsNCCylFoam())

    s.initialize()

    loam = [0.045, 0.43, 0.04, 1.6, 50]
    molarMass = 6.2e-2 * 1000
    a_in = 0.02
    a_out = 0.6
    s.createGrid([a_in], [a_out], [50])  # [cm]

    s.setHomogeneousIC(-100.)  # cm pressure head
    s.setOuterBC("noflux")  #  [cm/day]
    s.setInnerBC("noflux")  #  [cm/day]

    s.setParameter("Soil.BC.Bot.SType", "8")  # michaelisMenten (SType = Solute Type)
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
        
    # concentration in the soil to concentration in the water phase (g L-1) !!!!
    # print('nitrate_initial_values',nitrate_initial_values, molarMass,  s.molarDensityWat)
    #s.setICZ_solute(nitrate_initial_values)  # step-wise function, ascending order  # |\label{l63:ic_end}|
    s.setICZ_solute([nitrate_initial_values, nitrate_initial_values], [a_in, a_out])  # ascending order...


    if doMole:
        rs_uptake_Vmax = 3.26e-6 * 24 * 3600 * 1.e4 #/molarMass # (mol cm-2 day-1), Roose and Kirk (2009) # |\label{l63:MM_start}|
        rs_uptake_km = 5.8e-3 * 1.e4 /molarMass # (mol cm-3), Roose and Kirk (2009)
    else:
        rs_uptake_Vmax = 3.26e-6 * 24 * 3600 * 1.e4 # (g cm-2 day-1), Roose and Kirk (2009) # |\label{l63:MM_start}|
        rs_uptake_km = 5.8e-3 * 1.e4  # (g cm-3), Roose and Kirk (2009)
    kLin = 0.1 #cm/d  
    # s.setParameter("Soil.BC.Bot.SType", s.dumux_str(2)) #s.setInnerBC_solute(8)  # Michaelis Menten uptake
    # s.setParameter("Soil.BC.Bot.CValue", s.dumux_str(-rs_uptake_Vmax/10000000))

    s.setParameter("Soil.BC.Bot.SType", s.dumux_str(7))

    s.setParameter("RootSystem.Uptake.kLin", s.dumux_str(kLin)) 
    s.setParameter("RootSystem.Uptake.Vmax", s.dumux_str(rs_uptake_Vmax))  # active uptake parameters
    s.setParameter("RootSystem.Uptake.Km", s.dumux_str(rs_uptake_km))
    s.setParameter("Component.BufferPower", "1") 
    s.setParameter("Problem.Verbose", "0") 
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
    print('WaterContent', s.getWaterContent())

        
    # ax1.plot(points[:], x, col[0 % len(col)], label = "dumux {} days".format(s.simTime))
    # ax2.plot(points[:], y, col[0 % len(col)], label = "dumux {} days".format(s.simTime))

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
        print('y',y)
        xs.append(x)
        ys.append(y)
        # raise Exception
    return points, xs, ys

fig, (ax1, ax2) = plt.subplots(1, 2)
points, xs, y_mole = doSimulation(doMole = False)
ax1.plot(points[:], y_mole[0], "r", label = "dumuxMol 0")
ax1.plot(points[:], y_mole[1], "ro", label = "dumuxMol 10 days")
ax1.plot(points[:], y_mole[2], "ro", label = "dumuxMol 20 days")
ax2.plot(points[:], y_mole[0], "r", label = "dumuxMol 0")
ax2.plot(points[:], y_mole[1], "ro", label = "dumuxMol 10 days")
ax2.plot(points[:], y_mole[2], "ro", label = "dumuxMol 20 days")


points, xs, y_weight = doSimulation(doMole = True)
ax2.plot(points[:], y_weight[0], "g", label = "dumux 0")
ax2.plot(points[:], y_weight[1], "go", label = "dumux 10 days")
ax2.plot(points[:], y_weight[2], "go", label = "dumux 20 days")



data = np.loadtxt("data/comsol_c_diffUptLin.txt", skiprows = 8)#, delimiter=',')
z_comsol = data[:, 0]
ax2.plot(z_comsol + 0.02, data[:, 1], "k", label = "comsol 0")
ax2.plot(z_comsol + 0.02, data[:, 2], "k:", label = "comsol 10 days")
ax2.plot(z_comsol + 0.02, data[:, -1], "k:", label = "comsol 20 days")
ax2.set_xlabel('distance from the root axis (cm)')
ax2.set_ylabel('solute concentration (g/cm3)')

ax2.legend()

plt.show()
        