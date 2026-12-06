"""
Cylindrical 1D model, diffusion only (richards5c, DuMux), compared with COMSOL (comsol files/test_cyl_diff.mph)

water : IC -100 cm, no flux
solute: IC 0 at the inner and 5e-3 g/cm3 at the outer boundary (linear in r), no flux at both boundaries

richards5c in molar units, mixed and fully analytic Jacobian, no reactions, no decay, no sorption (see cyl5c.py)
everything scripted, no input file needed
"""
import matplotlib.pyplot as plt

import cyl5c

loam = [0.078, 0.43, 0.036, 1.56, 24.96]
a_in, a_out = 0.02, 0.6
times = [0., 1. / 24.]  # days


def setup(s, method):
    s.setHomogeneousIC(-100.)  # cm pressure head
    s.setOuterBC("noflux")
    s.setInnerBC("noflux")
    cyl5c.setICZ_solute(s, [0., 5.0e-3], [a_in, a_out])  # g/cm3 water, ascending order
    cyl5c.setSoluteBC(s, "Bot", cyl5c.constantFlux, 0.)  # no flux
    cyl5c.setSoluteBC(s, "Top", cyl5c.constantFlux, 0.)  # no flux
    cyl5c.initialize(s, loam)


res, timings = cyl5c.simulate(setup, times, a_in = a_in, a_out = a_out, n_cells = 50, diffusion = 1.9e-9)

data = cyl5c.load_comsol("data/comsol_c_diffusion.txt")
cyl5c.compare(res, data, [1, -1], times, 2, "concentration (g/cm3)")

fig, axes = plt.subplots(1, len(cyl5c.methods), figsize = (12, 5), sharey = True)
for j, m in enumerate(cyl5c.methods):
    ax = axes[j]
    points, _, y = res[m]
    ax.plot(points, y[0], "r", label = "dumux 0")
    ax.plot(points, y[1], "ro", label = "dumux 1hr")
    ax.plot(data[:, 0] + a_in, data[:, 1], "k", label = "comsol 0hr")
    ax.plot(data[:, 0] + a_in, data[:, -1], "k:", label = "comsol 1hr")
    ax.set_title(cyl5c.titles[m])
    ax.set_xlabel('distance from the root axis (cm)')
axes[0].set_ylabel('solute concentration (g/cm3)')
axes[-1].legend()
cyl5c.save_figure(fig, "test_cyl_diff")
plt.show()
