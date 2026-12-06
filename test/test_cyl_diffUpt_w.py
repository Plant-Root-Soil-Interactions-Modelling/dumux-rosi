"""
Cylindrical 1D model with water flow (richards5c, DuMux), compared with COMSOL (comsol files/test_cyl_diffUpt_w.mph)

water : IC = outer pressure head = -500 cm, inner uptake 0.5 cm/day
solute: IC 0.01 g/cm3, outer constantConcentration 0.02 g/cm3, inner outflow (solute leaves with the water),
        buffer power 1

richards5c in molar units, mixed and fully analytic Jacobian, no reactions, no decay, linear buffer power (see cyl5c.py)
everything scripted, no input file needed
"""
import matplotlib.pyplot as plt

import cyl5c

loam = [0.045, 0.43, 0.04, 1.6, 50]
a_in, a_out = 0.02, 0.6
times = [0., 10., 20.]  # days


def setup(s, method):
    s.setHomogeneousIC(-500.)  # cm pressure head
    s.setOuterBC("constantPressure", -500.)
    s.setInnerBC("fluxCyl", -0.5)  # [cm/day], negative = uptake
    cyl5c.setICZ_solute(s, [0.01, 0.01], [a_in, a_out])  # g/cm3 water
    cyl5c.setSoluteBC(s, "Top", cyl5c.constantConcentration, 0.02)  # outer, g/cm3 water
    cyl5c.setSoluteBC(s, "Bot", cyl5c.outflow)  # inner: solute leaves with the water
    cyl5c.initialize(s, loam)


res, timings = cyl5c.simulate(setup, times, a_in = a_in, a_out = a_out, n_cells = 50, diffusion = 1.e-9,
                              buffer_power = 1.)

data_c = cyl5c.load_comsol("data/comsol_c_diffUpt_w.txt")  # c * molarMassN [g/cm3]
data_h = cyl5c.load_comsol("data/comsol_h_diffUpt_w.txt")  # pressure head [cm]
comsol_cols = [1, 2, -1]  # 0, 10, 20 days
cyl5c.compare(res, data_c, comsol_cols, times, 2, "concentration (g/cm3)")
cyl5c.compare(res, data_h, comsol_cols, times, 1, "pressure head (cm)")

fig = cyl5c.plot_water_tests(res, data_c, data_h, times, comsol_cols)
cyl5c.save_figure(fig, "test_cyl_diffUpt_w")
plt.show()
