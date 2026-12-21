"""
Same as coupled_uptake.py (same input file, input/uptake.input), but runs coupled_1p2c_analytic_rb_amgumf:
analytic Jacobian for the soil, the roots and the root-soil coupling (see coupled_1p2c_analytic.cc),
and AMG for the soil block + UMFPack for the root block as linear solver
(dumux/linear/blockdiagamgumfpacksolver.hh, AMG settings in [LinearSolver] of input/uptake.input; needs libsuitesparse-dev).
Outputs are named uptake_analytic*, so they do not overwrite the outputs of coupled_uptake.py (uptake*).

build first: cd build-cmake/cpp/coupled_1pnc_richardsnc && make coupled_1p2c_analytic_rb_amgumf
"""
import os
import glob
import numpy as np
import matplotlib.pyplot as plt
import vtk
from vtk.util.numpy_support import vtk_to_numpy

# go to the right place
path = os.path.dirname(os.path.realpath(__file__))
os.chdir(path)
os.chdir("../../../build-cmake/cpp/coupled_1pnc_richardsnc")

name = "uptake_analytic"  # Problem.Name, set on the command line below (input/uptake.input has "uptake")
M_solute = 0.2  # solute molar mass [kg/mol] (= Component.MolarMass in input/uptake.input)
M_water = 0.018  # water molar mass [kg/mol]

# delete the outputs of earlier runs, so only this run's files are plotted
for f in glob.glob(name + "-*.vt[pu]") + glob.glob(name + ".pvd") + glob.glob(name + "_*.txt"):
    os.remove(f)

# solver tolerances, on the command line so that coupled_uptake.py (same input file) keeps the defaults:
# Newton.MaxRelativeShift 1e-5 (default 1e-8) saves about one Newton iteration per time step,
# LinearSolver.ResidualReduction 1e-4 (default 1e-6, set by the Newton solver) saves about a third of the linear solver iterations
solver_options = " -Newton.MaxRelativeShift 1e-5 -LinearSolver.ResidualReduction 1e-4"

# threads for the multithreaded assembly ([Assembly] Multithreading in input/uptake.input), unless set outside:
# on a 4-core laptop 4 threads were as fast as 8 (hyperthreading does not help)
os.environ.setdefault("DUMUX_NUM_THREADS", "4")

# run dumux
program = "coupled_1p2c_analytic_rb_amgumf"  # coupled_1p2c_analytic_rb: same, with the ILU0 linear solver
status = os.system("./" + program + " input/uptake.input -Problem.Name " + name + solver_options)
if status != 0:
    print(program + " stopped with an error, plotting the outputs it wrote so far")


def read(fname):
    """ cell data (dict of numpy arrays), cell sizes (volume in 3d, length in 1d) [m^3 or m], and cell depths [m] """
    r = vtk.vtkXMLUnstructuredGridReader() if fname.endswith(".vtu") else vtk.vtkXMLPolyDataReader()
    r.SetFileName(fname)
    r.Update()
    grid = r.GetOutput()
    cd = grid.GetCellData()
    data = {cd.GetArrayName(i): vtk_to_numpy(cd.GetArray(i)).astype(float) for i in range(cd.GetNumberOfArrays())}
    s = vtk.vtkCellSizeFilter()
    s.SetInputData(grid)
    s.Update()
    size = vtk_to_numpy(s.GetOutput().GetCellData().GetArray("Volume" if fname.endswith(".vtu") else "Length")).astype(float)
    centers = vtk.vtkCellCenters()
    centers.SetInputData(grid)
    centers.Update()
    z = vtk_to_numpy(centers.GetOutput().GetPoints().GetData())[:, 2]
    return data, size, z


# times of the outputs [s], from the pvd file
times = np.array([float(line.split('timestep="')[1].split('"')[0]) for line in open(name + ".pvd") if "timestep=" in line])

trans = np.loadtxt(name + "_actual_transpiration.txt", delimiter=",", ndmin=2)
t = trans[:, 0]
dt = np.diff(t)
collar_water = np.minimum(trans[:-1, 2], trans[1:, 3])  # [kg/s]
collar_fraction = np.divide(trans[1:, 8], trans[1:, 1], out=np.zeros(len(dt)), where=trans[1:, 1] != 0)  # solute mass fraction
water_out = np.concatenate(([0.], np.cumsum(collar_water * dt)))  # cumulative [kg]
solute_out = np.concatenate(([0.], np.cumsum(collar_water * collar_fraction * dt)))  # cumulative [kg]
solute_uptake = np.concatenate(([0.], np.cumsum(trans[1:, 10] * dt)))  # cumulative [kg]

# soil and xylem state at each output
soil_water, soil_solute, xylem_solute, w_out, s_out, s_up, xylem_p = [], [], [], [], [], [], []
for i, ti in enumerate(times):
    d, V, sz = read("{:s}-{:05d}.vtu".format(name, i))  # soil
    x = d["x^component_liq"]  # mole fraction
    sX = x * M_solute / (x * M_solute + (1. - x) * M_water)  # mass fraction
    water = d["water content"] * d["rho_liq"] * V  # [kg]
    soil_water.append(water.sum())
    soil_solute.append((water * sX).sum())
    d, L, rz = read("{:s}-{:05d}.vtp".format(name, i))  # roots
    rX = d["X^ABA_liq"]  # xylem solute mass fraction
    xylem_solute.append((d["rho"] * rX * np.pi * d["radius [m]"] ** 2 * L).sum())  # [kg] (porosity 1, cross section pi a^2)
    xylem_p.append((ti, d["p xylem [cm]"], rz))
    k = np.argmin(np.abs(t - ti))
    ok = abs(t[k] - ti) < 1.  # no row at the very last output: fluxes unknown
    w_out.append(water_out[k] if ok else np.nan)
    s_out.append(solute_out[k] if ok else np.nan)
    s_up.append(solute_uptake[k] if ok else np.nan)
sw, ss, rs = np.array(soil_water), np.array(soil_solute), np.array(xylem_solute)
w_out, s_out, s_up = np.array(w_out), np.array(s_out), np.array(s_up)

# plot (sX, sz, rX, rz: last output)
fig, ax = plt.subplots(2, 3, figsize=(19, 9))
c = "tab:green"
th = times / 3600.
ax[0, 0].plot(th, (sw[0] - sw) * 1e3, "o-", color=c, label=name + ": soil water loss")
ax[0, 0].plot(th, w_out * 1e3, "x--", color=c, markersize=10, label=name + ": collar outflow")
ax[0, 0].set_title("Water balance")
ax[0, 0].set_xlabel("Time (h)")
ax[0, 0].set_ylabel("Cumulative water (g)")

ax[0, 1].plot(th, (ss[0] - ss) * 1e6, "o-", color=c, label=name + ": soil solute loss")
ax[0, 1].plot(th, s_up * 1e6, "x--", color=c, markersize=10, label=name + ": root uptake")
ax[0, 1].plot(th, (rs - rs[0] + s_out) * 1e6, "s:", color=c, mfc="none", label=name + ": xylem storage + collar")
ax[0, 1].set_title("Solute balance")
ax[0, 1].set_xlabel("Time (h)")
ax[0, 1].set_ylabel("Cumulative solute (mg)")

shades = plt.cm.Greens(np.linspace(0.35, 1., len(xylem_p)))  # light = early, dark = late
for (ti, rp, rz_), sh in zip(xylem_p, shades):
    ax[0, 2].plot(rp, rz_ * 100, "+", color=sh, markersize=4, label="{:s}, {:g} h".format(name, ti / 3600))
ax[0, 2].set_title("Xylem pressure head, all outputs")
ax[0, 2].set_xlabel("Pressure head (cm)")
ax[0, 2].set_ylabel("Depth (cm)")

ax[1, 0].plot(rX, rz * 100, "+", color=c, label=name)
ax[1, 0].set_title("Xylem solute mass fraction, last output")
ax[1, 0].set_xlabel("Mass fraction (-)")
ax[1, 0].set_ylabel("Depth (cm)")

zl = np.unique(np.round(sz, 6))  # soil: mean, min and max of the mass fraction in each layer of cells
ax[1, 1].plot([sX[np.round(sz, 6) == z_].mean() for z_ in zl], zl * 100, "-", color=c, label=name + ": layer mean")
ax[1, 1].plot([sX[np.round(sz, 6) == z_].min() for z_ in zl], zl * 100, ":", color=c, label=name + ": layer min")
ax[1, 1].plot([sX[np.round(sz, 6) == z_].max() for z_ in zl], zl * 100, "--", color=c, label=name + ": layer max")
ax[1, 1].set_title("Soil solute mass fraction, last output")
ax[1, 1].set_xlabel("Mass fraction (-)")
ax[1, 1].set_ylabel("Depth (cm)")

ax[1, 2].plot(t / 3600, trans[:, 1] * 24 * 3600 * 1e3, "-", color=c, label=name + ": actual")
ax[1, 2].plot(t / 3600, trans[:, 2] * 24 * 3600 * 1e3, ":", color=c, label=name + ": potential")
ax[1, 2].set_title("Transpiration")
ax[1, 2].set_xlabel("Time (h)")
ax[1, 2].set_ylabel("Transpiration (g/day)")

for a in ax.flat:
    a.legend(fontsize="x-small" if a is ax[0, 2] else "small")
plt.tight_layout()
plt.savefig("coupled_uptake_analytic.png")
plt.show()
