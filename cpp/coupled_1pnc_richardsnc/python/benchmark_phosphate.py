''' Run Phosphate Benchmark '''
import sys; sys.path.append("../../../../CPlantBox/src/python_modules/")

import os
import matplotlib.pyplot as plt
from plantbox.visualisation.vtk_tools import *
import plantbox.functional.van_genuchten as vg
import math

# go to the right place
path = os.path.dirname(os.path.realpath(__file__))
os.chdir(path)
os.chdir("../../../build-cmake/cpp/coupled_1pnc_richardsnc")

A = (2 * 0.02 * math.pi) * 1  # cm2
trans = 1.e-7 * 1e-2 * 1000  # 1e-9 [kg/m2/s]
trans /= 1e4  # kg/cm2/s
trans = A * trans * (24.*3600.)  # kg/s -> kg/day
print("Transpiration", trans, "kg/day")  # in the input file

# # # Plot Comsol solution
comsol = np.loadtxt("python/gradients.txt", skiprows=9)
comsol0b = np.loadtxt("python/gradients_0b.txt", skiprows=9)
r_ = comsol[:, 0]
c_ = comsol[:, 15]
r0_ = comsol0b[:, 0]
c0_ = comsol0b[:, 15]
plt.plot(r_, c_, "g:")
plt.plot(r0_, c0_, "b:")

os.system("./coupled_1p2c input/benchmark_phosphate.input")

# solute concentration [g/cm3] from the soil output, which has the mole fraction x^component_liq (not the concentration)
import vtk
from vtk.util.numpy_support import vtk_to_numpy
reader = vtk.vtkXMLUnstructuredGridReader()
reader.SetFileName("benchmark_phosphate2-00001.vtu")
reader.Update()
cell_data = reader.GetOutput().GetCellData()
x_mol = vtk_to_numpy(cell_data.GetArray("x^component_liq")).astype(float)  # mole fraction [1]
rho_liq = vtk_to_numpy(cell_data.GetArray("rho_liq")).astype(float)  # [kg/m3]
M_solute, M_water = 0.2, 0.018  # molar masses [kg/mol] (Component.MolarMass in input/benchmark_phosphate.input)
X = x_mol * M_solute / (x_mol * M_solute + (1. - x_mol) * M_water)  # mass fraction [1]
c_ = X * rho_liq / 1000.  # [kg/m3] -> [g/cm3]
p_, y_ = read3D_vtp_data("benchmark_phosphate2-00001.vtu", 2)
h1_ = vg.pa2head(p_)
print(y_.shape)
print("pressure head", np.min(h1_), np.max(h1_))
print("concentration", np.min(c_), np.max(c_))
print("coordinate", np.min(y_), np.max(y_))

# plt.plot(y_, h1_, "r")
# plt.ylabel("$\psi$ cm pressure head")

row = np.abs(y_[:, 1]) == np.min(np.abs(y_[:, 1]))  # the row of cells through the root (y = 0)
order = np.argsort(y_[row, 0])
plt.plot(y_[row, 0][order] * 100, c_[row][order], "r")  # x coordinate [m] -> [cm]
plt.ylabel("g/cm3")
plt.xlabel("cm")
plt.legend(["Comsol", "Comsol_{b0}", "Dumux"])
plt.title("Results after 14 days")

plt.show()
