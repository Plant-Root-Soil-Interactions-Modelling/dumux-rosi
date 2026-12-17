#
# Root box root system simulation (see rb_rootsytem.input TODO missing?)
#
# D. Leitner, 2018
#
import sys; sys.path.append("../../../../CPlantBox/src/python_modules/")

import os
import matplotlib.pyplot as plt
from plantbox.visualisation.vtk_tools import *
import plantbox.functional.van_genuchten as vg

# go to the right place
path = os.path.dirname(os.path.realpath(__file__))
os.chdir(path)
os.chdir("../../../build-cmake/cpp/roots_1p")

import glob
import numpy as np

name = "rb_rootsystem"  # = Problem.Name in input/rb_rootsystem.input

# delete the outputs of earlier runs, so only this run's files are plotted
for f in glob.glob(name + "-*.vtp") + glob.glob(name + ".pvd") + glob.glob(name + "_actual_transpiration.txt"):
    os.remove(f)

# run dumux
status = os.system("./rootsystem_rb input/rb_rootsystem.input")
if status != 0:
    print("rootsystem_rb stopped with an error, plotting the outputs it wrote so far")

# plot
files = sorted(glob.glob(name + "-*.vtp"))  # 00000 = initial condition, then one file per check time
if not files:
    sys.exit("no output files found, nothing to plot")
first = files[1] if len(files) > 1 else files[0]  # first output after the start (or the initial condition)
last = files[-1]


def load(name, field="pXylem [cm]"):
    """xylem pressure head [cm] and depth [m] of each segment (cell data)"""
    cd = read_vtp(name).GetCellData()
    names = [cd.GetArrayName(i) for i in range(cd.GetNumberOfArrays())]
    h_, z_ = read3D_vtp_data(name, names.index(field), True)
    return h_, z_[:, 2]


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 6), sharey=True)

# left panel: first and last output (last drawn first, so the shorter early root system stays visible on top)
for name, style in [(last, "r+"), (first, "b+")]:
    h_, z_ = load(name)
    ax1.plot(h_, z_, style, label=name)
ax1.set_title("First and last output")
ax1.set_xlabel("Xylem pressure (cm)")
ax1.set_ylabel("Depth (m)")
h, l = ax1.get_legend_handles_labels()
ax1.legend(h[::-1], l[::-1])  # legend in time order

# right panel: every output, coloured from early (light) to late (dark)
colors = plt.cm.viridis_r(np.linspace(0.1, 1., len(files)))
for name, c in reversed(list(zip(files, colors))):  # latest (longest) first, earliest on top
    h_, z_ = load(name)
    ax2.plot(h_, z_, "+", color=c, markersize=4, label=name)
ax2.set_title("All outputs")
ax2.set_xlabel("Xylem pressure (cm)")
h, l = ax2.get_legend_handles_labels()
ax2.legend(h[::-1], l[::-1], fontsize="small")  # legend in time order

plt.tight_layout()
plt.show()
