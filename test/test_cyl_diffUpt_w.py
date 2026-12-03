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
Cylindrical 1D model with water flow (DuMux), compared with COMSOL (comsol files/test_cyl_diffUpt_w.mph)

water : IC = outer pressure head = -500 cm, inner uptake 0.5 cm/day
solute: IC 0.01 g/cm3, outer constantConcentration 0.02 g/cm3, inner outflow (solute leaves with the water),
        buffer power 1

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
    s.createGrid([a_in], [a_out], [50])  # [cm]

    s.setHomogeneousIC(-500.)  # cm pressure head
    s.setOuterBC("constantPressure", -500.)
    s.setInnerBC("fluxCyl", -0.5)   #  [cm/day], negative = uptake

    s.setParameter("Component.MolarMass", s.dumux_str(molarMass/1000.))  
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
    s.setParameter("Component.BufferPower", "1")  # buffer power = \rho * Kd [1], same as bufferPower in COMSOL

    # solute BC: outer = fixed concentration (2x IC, as c_ip*2 in COMSOL), inner = outflow (COMSOL Outflow)
    c_out = 0.02  # g/cm3 water
    if doMole:
        c_out_bc = c_out / molarMass  # mol/cm3 water
    else:
        c_out_bc = c_out  # g/cm3 water
    s.setParameter("Soil.BC.Top.SType", s.dumux_str(1))  # constantConcentration (outer)
    s.setParameter("Soil.BC.Top.CValue", s.dumux_str(c_out_bc)) #g/cm3 or mol/cm3
    s.setParameter("Soil.BC.Bot.SType", s.dumux_str(6))  # outflow (inner): solute leaves with the water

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
points, h_mole,      y_mole      = doSimulation(doMole = True)
points, h_moleAna,   y_moleAna   = doSimulation(doMole = True,  doAna = True)
points, h_weight,    y_weight    = doSimulation(doMole = False)
points, h_weightAna, y_weightAna = doSimulation(doMole = False, doAna = True)

def load_comsol(fname):
    """ COMSOL line-graph export: arc length (cm) from r0, then one column per time; None if not exported yet """
    if not os.path.exists(fname):
        print("COMSOL file not found, plotting dumux only:", fname)
        return None
    return np.loadtxt(fname, skiprows = 8)

data_c = load_comsol("data/comsol_c_diffUpt_w.txt")  # c * molarMassN [g/cm3]
data_h = load_comsol("data/comsol_h_diffUpt_w.txt")  # pressure head [cm]
comsol_cols = [1, 2, -1]                      # 0, 10, 20 days

times  = [0, 10, 20]
colors = ["tab:blue", "tab:orange", "tab:green"]   # color = time

def plot_panel(ax, y_mol, y_w, comsol = None):
    for i, (t, c) in enumerate(zip(times, colors)):
        # COMSOL: wide transparent band underneath (only if available)
        if comsol is not None:
            ax.plot(comsol[:, 0] + 0.02, comsol[:, comsol_cols[i]], "-", color = c, lw = 5, alpha = 0.3)  # arc length -> r
        # dumux Mol: large hollow circles
        ax.plot(points, y_mol[i], "o", color = c, mfc = "none", ms = 8, mew = 1.5,
                markevery = (0, 2))
        # dumux (mass fraction): small crosses, offset markers
        ax.plot(points, y_w[i], "x", color = c, ms = 6, mew = 1.5,
                markevery = (1, 2))
    ax.set_xlabel('distance from the root axis (cm)')

fig, axes = plt.subplots(2, 2, figsize = (13, 9), sharex = True, sharey = 'row')
(ax1, ax2), (ax3, ax4) = axes

# top row: solute concentration
plot_panel(ax1, y_mole,    y_weight,    comsol = data_c)
plot_panel(ax2, y_moleAna, y_weightAna, comsol = data_c)
ax1.set_ylabel('solute concentration (g/cm3)')
ax1.set_title('numeric differentiation')
ax2.set_title('semi-analytic differentiation')

# bottom row: pressure head
plot_panel(ax3, h_mole,    h_weight,    comsol = data_h)
plot_panel(ax4, h_moleAna, h_weightAna, comsol = data_h)
ax3.set_ylabel('pressure head (cm)')

# legends: time (color) and method (style)
time_handles = [Line2D([], [], color = c, lw = 3, label = f"{t} days")
                for t, c in zip(times, colors)]
method_handles = [
    Line2D([], [], color = "gray", lw = 5, alpha = 0.3, label = "COMSOL"),
    Line2D([], [], color = "gray", marker = "o", mfc = "none", ms = 8, ls = "none",
           label = "dumux Mol"),
    Line2D([], [], color = "gray", marker = "x", ms = 6, ls = "none",
           label = "dumux"),
]
leg1 = ax2.legend(handles = time_handles, title = "time", loc = "upper right")
ax2.add_artist(leg1)
ax2.legend(handles = method_handles, title = "method", loc = "center right")

plt.tight_layout()
plt.show()