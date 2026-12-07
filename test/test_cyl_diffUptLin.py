"""
Cylindrical 1D model, diffusion and linear uptake at the root surface (richards5c, DuMux),
compared with COMSOL (comsol files/test_cyl_diffUptLinear.mph)

water : IC -100 cm, no flux
solute: IC 0.01 g/cm3, buffer power 1, inner linear uptake F = kLin * c (kLin = 0.1 cm/day), outer no flux

richards5c has no linear solute BC (type 7 in richardsnc), it is replaced by Michaelis Menten with a very large Km:
F = Vmax * c / (Km + c) with Vmax = kLin * Km, the relative difference to kLin * c is c / Km < 1e-7 here

richards5c in molar units, mixed and fully analytic Jacobian, no reactions, no decay, linear buffer power (see cyl5c.py)
everything scripted, no input file needed
"""
import matplotlib.pyplot as plt

import cyl5c

loam = [0.045, 0.43, 0.04, 1.6, 50]
a_in, a_out = 0.02, 0.6
times = [0., 10., 20.]  # days

kLin = 0.1  # cm/day
km_lin = 1.e4  # mol cm-3, >> c (~1.6e-4 mol cm-3)


def setup(s, method):
    s.setHomogeneousIC(-100.)  # cm pressure head
    s.setOuterBC("noflux")
    s.setInnerBC("noflux")
    cyl5c.setICZ_solute(s, [0.01, 0.01], [a_in, a_out])  # g/cm3 water
    cyl5c.setSoluteBC(s, "Bot", cyl5c.michaelisMenten)  # linear uptake (inner), see above
    cyl5c.setSoluteBC(s, "Top", cyl5c.constantFlux, 0.)  # no flux (outer)
    s.setParameter("RootSystem.Uptake.Vmax", s.dumux_str(kLin * km_lin))  # mol cm-2 day-1
    s.setParameter("RootSystem.Uptake.Km", s.dumux_str(km_lin))  # mol cm-3
    cyl5c.initialize(s, loam)


res, timings = cyl5c.simulate(setup, times, a_in = a_in, a_out = a_out, n_cells = 50, diffusion = 1.e-9,
                              buffer_power = 1.)

data = cyl5c.load_comsol("data/comsol_c_diffUptLin.txt")
cyl5c.compare(res, data, [1, 2, -1], times, 2, "concentration (g/cm3)")

fig, axes = plt.subplots(1, len(cyl5c.methods), figsize = (12, 5), sharey = True)
for j, m in enumerate(cyl5c.methods):
    ax = axes[j]
    points, _, y = res[m]
    ax.plot(points, y[0], "r", label = "dumux 0")
    ax.plot(points, y[1], "ro", label = "dumux 10 days")
    ax.plot(points, y[2], "go", label = "dumux 20 days")
    ax.plot(data[:, 0] + a_in, data[:, 1], "k", label = "comsol 0")
    ax.plot(data[:, 0] + a_in, data[:, 2], "k:", label = "comsol 10 days")
    ax.plot(data[:, 0] + a_in, data[:, -1], "k--", label = "comsol 20 days")
    ax.set_title(cyl5c.titles[m])
    ax.set_xlabel('distance from the root axis (cm)')
axes[0].set_ylabel('solute concentration (g/cm3)')
axes[-1].legend()
cyl5c.save_figure(fig, "test_cyl_diffUptLin")
plt.show()
