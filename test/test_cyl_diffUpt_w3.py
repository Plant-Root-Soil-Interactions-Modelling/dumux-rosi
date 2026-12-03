from rosi.rosi_richardsnc_cyl import RichardsNCCylFoam, RichardsNCCylFoamAna  # C++ part (Dumux binding)
from rosi.rosi_richardsnc_cylMol import RichardsNCCylFoamMol, RichardsNCCylFoamMolAna
from rosi.richards import RichardsWrapper  # Python part

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import os
from mpi4py import MPI; comm = MPI.COMM_WORLD; rank = comm.Get_rank()
import time
'''
test the same BC as before, but this time with actual dirichlet for the 
inner boundary, instead of the pseudo dirichlet (by using adapted neumann BC)
'''

def doSimulation(doMole = False, doAna = False):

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
    molarMass = 6.2e-2 * 1000  # g/mol
    a_in = 0.02
    a_out = 0.6
    s.createGrid([a_in], [a_out], [100])  # [cm], fine grid needed for the steep head gradient at the inner Dirichlet face

    h_in = -5000.  # cm
    h_out = -100.  # cm
    s.setICZ([h_in, h_out], [a_in, a_out])  # cm pressure head, linear in r (ascending order)
    s.setInnerBC("constantPressure", h_in)
    s.setOuterBC("freeDrainage")

    s.setParameter("Component.MolarMass", s.dumux_str(molarMass / 1000.))
    s.setParameter("Component.LiquidDiffusionCoefficient", "1.e-9")


    c_in = 0.01   # g/cm3 water
    c_out = 0.02  # g/cm3 water
    if doMole:  # [g/cm3 wat] / [g/mol] / [mol wat/cm3 wat] = [mol/mol wat]
        ic_in = c_in / molarMass / s.molarDensityWat
        ic_out = c_out / molarMass / s.molarDensityWat
        c_out_bc = c_out / molarMass  # mol/cm3 water
    else:  # g/g water
        ic_in = c_in
        ic_out = c_out
        c_out_bc = c_out  # g/cm3 water
    s.setICZ_solute([ic_out, ic_in], [a_in, a_out])  # linear in r (ascending order)

    s.setParameter("Component.BufferPower", "0")
    s.setParameter("Soil.BC.Bot.SType", s.dumux_str(1))  # constantConcentration (inner)
    s.setParameter("Soil.BC.Bot.CValue", s.dumux_str(c_out_bc))  # g/cm3 or mol/cm3
    s.setParameter("Soil.BC.Top.SType", s.dumux_str(6))  # outflow (outer)

    s.setVGParameters([loam])
    s.initializeProblem(maxDt = 0.05)
    s.setCriticalPressure(-15000)  # cm pressure head

    if rank == 0:
        print(s)

    times = [0., 1., 2.]  # days
    s.ddt = 1.e-5

    xs = []
    ys = []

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

data_c = load_comsol("data/comsol_c_diffUpt_w3.txt")  # c * molarMassN [g/cm3]
data_h = load_comsol("data/comsol_h_diffUpt_w3.txt")  # pressure head [cm]
comsol_cols = [1, 2, -1]  # 0, 1, 2 days

times  = [0, 1, 2]
colors = ["tab:blue", "tab:orange", "tab:green"]  # color = time

def plot_panel(ax, y_mol, y_w, comsol = None):
    for i, (t, c) in enumerate(zip(times, colors)):
        # COMSOL: wide transparent band underneath (only if available)
        if comsol is not None:
            ax.plot(comsol[:, 0] + 0.02, comsol[:, comsol_cols[i]], "-", color = c, lw = 5, alpha = 0.3)  # arc length -> r
        # dumux Mol: large hollow circles
        ax.plot(points, y_mol[i], "o", color = c, mfc = "none", ms = 6, mew = 1.2)
        # dumux (mass fraction): small crosses, one per cell
        ax.plot(points, y_w[i], "x", color = c, ms = 4, mew = 1.2)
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
leg1 = ax2.legend(handles = time_handles, title = "time", loc = "upper left")
ax2.add_artist(leg1)
ax2.legend(handles = method_handles, title = "method", loc = "lower right")

plt.tight_layout()
plt.show()
