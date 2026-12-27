"""
Runs scenario 2 of Jorda et al. 2021 (input/jorda2021_scenario2.input, 140 days) with all speed-ups (input/fast_settings.input),
and plots the results. The figures are written to python/jorda2021/

The simulation takes about 3 hours. Set run_dumux = False to plot the outputs of the last run again.
build first: cd build-cmake/cpp/coupled_1pnc_richardsnc && make coupled_1p2c_analytic_rb_amgumf
"""
import os
import numpy as np
import matplotlib.pyplot as plt
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.integrate import cumulative_trapezoid
from plantbox.visualisation import figure_style

run_dumux = True

# go to the right place
path = os.path.dirname(os.path.realpath(__file__))
os.chdir(path)
os.chdir("../../../build-cmake/cpp/coupled_1pnc_richardsnc")

name = "jorda2021_scenario2"  # = Problem.Name in input/jorda2021_scenario2.input
results = path + "/jorda2021/"
os.makedirs(results, exist_ok=True)

# run dumux, with free drainage at the bottom (the input file has a constant pressure head)
if run_dumux:
    os.environ.setdefault("DUMUX_NUM_THREADS", "4")
    status = os.system("./coupled_1p2c_analytic_rb_amgumf input/jorda2021_scenario2.input -Soil.BC.Bot.Type 5")
    if status != 0:
        raise SystemExit("dumux stopped with an error, no plots")

# parameters, as in input/jorda2021_scenario2.input
M_solute = 0.3  # solute molar mass [kg/mol]
M_water = 0.018  # water molar mass [kg/mol]
bulk_density = 1.5  # [g/cm3]
freundlich_K = 0.255  # [(mg/kg)/(mg/L)^n]
freundlich_n = 0.9  # [1]
freundlich_c_min = 1.e-10  # linear isotherm below this concentration [g/cm3]
area = 75 * 15  # soil surface [cm2]
applied = 1.e-5 * area * 1.e3  # 1 kg/ha = 1e-5 g/cm2 -> [mg]
wilting_point = -15000  # [cm]

# net rain (rain - evaporation) from the input file: time [day] and rate [cm/day]
lines = open("input/jorda2021_scenario2.input").readlines()
climate = lines[[line.startswith("[Climate]") for line in lines].index(True):]  # the file from [Climate] on
rain = np.array([line for line in climate if line.startswith("Precipitation")][0].split("#")[0].split()[2:], dtype=float)
rain_time = np.array([line for line in climate if line.startswith("Time")][0].split("#")[0].split()[2:], dtype=float)
rain_cumulative = cumulative_trapezoid(rain, rain_time, initial=0)  # [cm]


def read(fname):
    """ cell data (dict of numpy arrays), cell sizes (volume in 3d, length in 1d) [m^3 or m], and cell centers [m] """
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
    return data, size, vtk_to_numpy(centers.GetOutput().GetPoints().GetData()).astype(float)


def sorbed_concentration(c):
    """ sorbed solute per soil volume [g/cm3] for the dissolved concentration c [g/cm3], Freundlich isotherm """
    c_ = np.maximum(c, freundlich_c_min)
    return bulk_density * freundlich_K * (c_ * 1.e6) ** freundlich_n * 1.e-6 * c / c_


# transpiration and uptake over time
data = np.loadtxt(name + "_actual_transpiration.txt", delimiter=",")
t = data[:, 0] / (24 * 3600)  # [day]
dt = np.diff(data[:, 0])  # [s]
potential = data[:-1, 2]  # [kg/s]
actual = np.minimum(potential, data[1:, 3])  # [kg/s]
collar_fraction = data[1:, 8] / data[1:, 1]  # solute mass fraction at the collar [1]
collar_h = (data[:, 4] - 1.e5) / (1.e3 * 9.81) * 100  # collar pressure, Pa -> cm
water_out = np.concatenate(([0.], np.cumsum(actual * dt))) * 1.e3 / area  # cumulative [cm]
solute_out = np.concatenate(([0.], np.cumsum(actual * collar_fraction * dt))) * 1.e6  # cumulative [mg]
uptake = np.concatenate(([0.], np.cumsum(data[1:, 10] * dt))) * 1.e6  # cumulative [mg]
potential *= 24 * 3600 * 1.e3 / area * 10  # [kg/s] -> [mm/day]
actual *= 24 * 3600 * 1.e3 / area * 10

# soil and roots at each output (times from the pvd file)
times = np.array([float(line.split('timestep="')[1].split('"')[0]) for line in open(name + ".pvd") if "timestep=" in line]) / (24 * 3600)
soil_water, soil_solute, xylem_solute = [], [], []
soil, roots = [], []
for i in range(len(times)):
    d, V, centers = read("{:s}-{:05d}.vtu".format(name, i))  # soil
    x = d["x^component_liq"]  # mole fraction
    X = x * M_solute / (x * M_solute + (1. - x) * M_water)  # mass fraction
    c = np.maximum(X, 0.) * d["rho_liq"] * 1.e-3  # dissolved [g/cm3]
    soil_water.append((d["water content"] * V).sum() * 1.e6 / area)  # [cm]
    soil_solute.append(((d["water content"] * c + sorbed_concentration(c)) * V).sum() * 1.e9)  # [mg]
    soil.append((d["pressure head"], d["water content"], X))
    z_soil = np.round(centers[:, 2] * 100, 4)  # [cm]
    d, L, centers = read("{:s}-{:05d}.vtp".format(name, i))  # roots
    xylem_solute.append((d["rho"] * d["X^ABA_liq"] * np.pi * d["radius [m]"] ** 2 * L).sum() * 1.e6)  # [mg]
    roots.append((d["p xylem [cm]"], d["X^ABA_liq"], centers * 100, L.sum()))
soil_water, soil_solute, xylem_solute = np.array(soil_water), np.array(soil_solute), np.array(xylem_solute)
z = np.unique(z_soil)  # soil layers
layers = [z_soil == z_ for z_ in z]
shades = plt.cm.Blues(np.linspace(0.3, 1., len(times)))  # light = early, dark = late

print("transpiration {:.2f} cm, potential {:.2f} cm".format(water_out[-1], np.sum(potential * dt) / (24 * 3600) / 10))
print("water stress on {:.1f} days".format(np.sum(dt[actual < 0.99 * potential]) / (24 * 3600)))
print("solute: applied {:.3f} mg, in the soil {:.3f} mg, uptake {:.3f} mg".format(applied, soil_solute[-1], uptake[-1]))

# Figure 1: overview
fig, ax = figure_style.subplots12large(2, 3)
ax[0, 0].plot(times, soil_water[0] - soil_water, "bo-", label="soil water loss")
ax[0, 0].plot(t, water_out, "g", label="transpiration")
ax[0, 0].plot(t, np.interp(t, rain_time, rain_cumulative), "c:", label="rain - evaporation")
ax[0, 0].set_title("Water balance")
ax[0, 0].set_xlabel("Time (day)")
ax[0, 0].set_ylabel("Cumulative water (cm)")
ax[0, 0].legend()

ax[0, 1].axhline(applied, color="k", linestyle=":", label="applied")
ax[0, 1].plot(times, soil_solute, "bo-", label="in the soil")
ax[0, 1].plot(t, uptake, "g", label="root uptake")
ax[0, 1].plot(times, xylem_solute + np.interp(times, t, solute_out), "rx", label="xylem + collar outflow")
ax[0, 1].set_title("Solute balance")
ax[0, 1].set_xlabel("Time (day)")
ax[0, 1].set_ylabel("Solute (mg)")
ax[0, 1].legend()

for (h, X, centers, length), shade in zip(roots, shades):
    ax[0, 2].plot(h, centers[:, 2], ".", color=shade, markersize=2)
ax[0, 2].set_title("Xylem pressure (light = early, dark = late)")
ax[0, 2].set_xticks([-15000, -10000, -5000, 0])
ax[0, 2].set_xlabel("Pressure head (cm)")
ax[0, 2].set_ylabel("Depth (cm)")

h, X, centers, length = roots[-1]
ax[1, 0].plot(X, centers[:, 2], "g.", markersize=2)
ax[1, 0].set_title("Xylem solute, day {:g}".format(times[-1]))
ax[1, 0].set_xlabel("Mass fraction (-)")
ax[1, 0].set_ylabel("Depth (cm)")

h, theta, X = soil[-1]
ax[1, 1].plot([X[layer].mean() for layer in layers], z, "b", label="layer mean")
ax[1, 1].plot([X[layer].min() for layer in layers], z, "b:", label="layer min")
ax[1, 1].plot([X[layer].max() for layer in layers], z, "b--", label="layer max")
ax[1, 1].set_title("Soil solute, day {:g}".format(times[-1]))
ax[1, 1].set_xlabel("Mass fraction (-)")
ax[1, 1].set_ylabel("Depth (cm)")
ax[1, 1].legend()

ax[1, 2].plot(t[1:], potential, "k", label="potential")
ax[1, 2].plot(t[1:], actual, "g", label="actual")
ax[1, 2].set_title("Transpiration")
ax[1, 2].set_xlabel("Time (day)")
ax[1, 2].set_ylabel("Transpiration (mm day$^{-1}$)")
ax[1, 2].legend()
plt.tight_layout()
plt.savefig(results + name + "_overview.png")

# Figure 2: water stress
fig, ax = figure_style.subplots11large(3, 1, sharex=True)
ax[0].plot(rain_time, rain * 10, "b")
ax[0].set_xlim(0, times[-1])
ax[0].set_ylabel("Rain - evaporation\n(mm day$^{-1}$)")
ax[1].plot(t[1:], potential, "k", label="potential")
ax[1].plot(t[1:], actual, "g", label="actual")
ax[1].fill_between(t[1:], actual, potential, color="r", alpha=0.2, label="water stress")
ax[1].set_ylabel("Transpiration\n(mm day$^{-1}$)")
ax[1].legend()
ax[2].plot(t, collar_h, "g", label="collar")
ax[2].axhline(wilting_point, color="k", linestyle=":", label="wilting point")
ax[2].set_ylabel("Pressure head (cm)")
ax[2].set_xlabel("Time (day)")
ax[2].legend()
plt.tight_layout()
plt.savefig(results + name + "_transpiration.png")

# Figure 3: soil water at all outputs
fig, ax = figure_style.subplots12(1, 2, sharey=True)
for (h, theta, X), time, shade in zip(soil, times, shades):
    ax[0].plot([h[layer].mean() for layer in layers], z, color=shade)
    ax[1].plot([theta[layer].mean() for layer in layers], z, color=shade, label="day {:g}".format(time))
ax[0].set_xscale("symlog", linthresh=10)
ax[0].set_xlabel("Soil pressure head (cm)")
ax[0].set_ylabel("Depth (cm)")
ax[1].set_xlabel("Water content (-)")
ax[1].legend(fontsize="x-small", loc="center left", bbox_to_anchor=(1, 0.5))
plt.tight_layout()
plt.savefig(results + name + "_soil.png")

# Figure 4: root system from the side at days 20, 70 (dry), 100 (dry), and 140
fig, ax = plt.subplots(1, 4, figsize=(16, 7), sharey=True, layout="constrained")
for a, i in zip(ax, [3, 8, 11, 15]):
    h, X, centers, length = roots[i]
    points = a.scatter(centers[:, 0], centers[:, 2], c=h, s=1, vmin=wilting_point, vmax=0)
    a.set_title("day {:g}: {:.0f} m".format(times[i], length))
    a.set_xlabel("x (cm)")
    a.set_xlim(-37.5, 37.5)
    a.set_aspect("equal")
ax[0].set_ylabel("Depth (cm)")
fig.colorbar(points, ax=ax, shrink=0.7, label="Xylem pressure head (cm)")
plt.savefig(results + name + "_roots.png")

# Figure 5: wall time, from the cumulative wall times [s] in the timing file
parts = ["assembly", "linear solver", "Newton update", "Newton other", "root growth", "output (VTK)", "bookkeeping", "rest"]
timing = np.loadtxt(name + "_timing.txt", delimiter=",")
fig, ax = figure_style.subplots12(1, 1)
bars = ax.barh(parts, timing[-1, 5:] / 60)
ax.bar_label(bars, fmt=" %.1f")
ax.invert_yaxis()
ax.margins(x=0.1)
ax.set_xlabel("Wall time (min)")
ax.set_title("Total {:.2f} h, {:d} time steps".format(timing[-1, 4] / 3600, len(timing)))
plt.tight_layout()
plt.savefig(results + name + "_runtime.png")

plt.show()
