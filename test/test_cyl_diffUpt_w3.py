"""
Cylindrical 1D model with water flow (richards5c, DuMux), compared with COMSOL (comsol files/test_cyl_diffUpt_w3.mph)

Same as test_cyl_diffUpt_w2.py, but with an actual Dirichlet face at the inner boundary
(water constantPressure and solute constantConcentration), instead of the pseudo Dirichlet (Robin) flux

water : IC linear in r from -5000 cm (inner) to -100 cm (outer), inner constantPressure -5000 cm, outer freeDrainage
solute: IC linear in r from 0.02 (inner) to 0.01 g/cm3 (outer), inner constantConcentration 0.02 g/cm3,
        outer outflow (solute leaves with the water), no buffer power


richards5c in molar units, mixed and fully analytic Jacobian, no reactions, no decay, no sorption (see cyl5c.py)
everything scripted, no input file needed
"""
import matplotlib.pyplot as plt

import cyl5c

loam = [0.045, 0.43, 0.04, 1.6, 50]
a_in, a_out = 0.02, 0.6
times = [0., 1., 2.]  # days
h_in, h_out = -5000., -100.  # cm
c_in, c_out = 0.01, 0.02  # g/cm3 water

freeDrainage = 5


def setup(s, method):
    s.setICZ([h_in, h_out], [a_in, a_out])  # cm pressure head, linear in r (ascending order)
    s.setInnerBC("constantPressure", h_in)
    s.setParameter("Soil.BC.Top.Type", str(freeDrainage))  # outer (the wrapper's setOuterBC has no freeDrainage)
    s.setParameter("Soil.BC.Top.Value", "0")
    cyl5c.setICZ_solute(s, [c_out, c_in], [a_in, a_out])  # linear in r (ascending order)
    cyl5c.setSoluteBC(s, "Bot", cyl5c.constantConcentration, c_out)  # inner, g/cm3 water
    cyl5c.setSoluteBC(s, "Top", cyl5c.outflow)  # outer
    cyl5c.initialize(s, loam, maxDt = 0.05)


# Flux.UpwindWeight = 0.5 (SolverBase default), as in the richardsnc version of this test:
# full upwinding (1) takes krw of the wetter cell at the steep inner face and overestimates the outflow there
res, timings = cyl5c.simulate(setup, times, a_in = a_in, a_out = a_out, n_cells = 100, diffusion = 1.e-9,
                              upwind_weight = 0.5)

data_c = cyl5c.load_comsol("data/comsol_c_diffUpt_w3.txt")  # c * molarMassN [g/cm3]
data_h = cyl5c.load_comsol("data/comsol_h_diffUpt_w3.txt")  # pressure head [cm]
comsol_cols = [1, 2, -1]  # 0, 1, 2 days
cyl5c.compare(res, data_c, comsol_cols, times, 2, "concentration (g/cm3)")
cyl5c.compare(res, data_h, comsol_cols, times, 1, "pressure head (cm)")

fig = cyl5c.plot_water_tests(res, data_c, data_h, times, comsol_cols)
cyl5c.save_figure(fig, "test_cyl_diffUpt_w3")
plt.show()
