"""
Shared setup for the cylindrical richards5c tests (test_cyl_*.py), compared with COMSOL

Same test cases as the richardsnc tests in dumuxtemp, but with the richards5c model (rosi_richards5c_cyl):
  - molar units only (richards5c always uses mole fractions)
  - Jacobian: water analytic + solutes numeric (Richards5CCylFoamAna) or all equations analytic (Richards5CCylFoamAnaFull),
    both with Problem.useExtrusion = true
  - only one solute (C1); the solid components (C2 = CSS2, C3 = decayed C) are 0 and stay 0:
    no biochemical reactions, no decay, no dynamic adsorption (css1Function 0, or 4 = linear buffer power)

Differences to richardsnc that are handled here:
  - parameter names: Soil.IC.C1 / C1Z, Soil.BC.Top/Bot.C1Type / C1Value, 1.Component.*
  - Soil.BC.Top/Bot.C1Value (constantConcentration) is a mole fraction, not a concentration
  - Soil.BC.dzScaling = 1 (boundary distance = cell center to face, as k_dz = 1 in richardsnc; richards5c default doubles it)
  - the buffer power is the linear sorption css1Function 4 (Component.BufferPower)
  - solve(saveInnerDumuxValues_ = False): the saved inner values evaluate the CSS2 kinetics, which throws for css1Function 0 / 4
"""
import os
import sys
import time

import numpy as np

_here = os.path.dirname(os.path.abspath(__file__))
_rosi = os.path.dirname(_here)
sys.path.insert(0, os.path.join(_rosi, "experimental", "fixedPointIter2", "modules"))
sys.path.insert(0, os.path.join(_rosi, "build-cmake", "cpp", "python_binding"))
sys.path.append(os.path.join(_rosi, "..", "CPlantBox"))
sys.path.append(os.path.join(_rosi, "..", "CPlantBox", "src"))

from rosi_richards5c_cyl import Richards5CCylFoamAna, Richards5CCylFoamAnaFull  # C++ part (Dumux binding)
from richards_no_mpi import RichardsNoMPIWrapper  # Python part (1d FoamGrid)

# Jacobian: mixed = water analytic + solutes numeric, analytic = all equations analytic
models = {"mixed": Richards5CCylFoamAna,
          "analytic": Richards5CCylFoamAnaFull}
methods = list(models)
titles = {"mixed": "mixed (water analytic, solute numeric)",
          "analytic": "analytic differentiation"}

molarMass = 6.2e-2 * 1000  # g/mol (nitrate)
molarDensityWat = 1. / 18.  # mol water / cm3 water (SimpleH2O: 1000 kg/m3, 18 g/mol)

# Soil.BC.*.C1Type
constantConcentration = 1
constantFlux = 2
outflow = 6
michaelisMenten = 8


def c2x(c):
    """ concentration [g/cm3 water] -> mole fraction [mol/mol water] """
    return np.asarray(c) / molarMass / molarDensityWat


def x2c(x):
    """ mole fraction [mol/mol water] -> concentration [g/cm3 water] """
    return np.asarray(x) * molarMass * molarDensityWat


def create(method, a_in = 0.02, a_out = 0.6, n_cells = 50, diffusion = 1.e-9, buffer_power = 0., upwind_weight = 1.):
    """ creates the richards5c model and sets everything that is the same for all tests
        (call the test specific setters afterwards, then initialize())
        upwind_weight: Flux.UpwindWeight, 1 = full upwinding of krw (and of the concentration),
        0.5 = arithmetic mean (the SolverBase default, used by the original w2 and w3 tests)
        note: DuMux reads it once per process and module (static), so use the same value for all runs of one script """
    s = RichardsNoMPIWrapper(models[method]())
    s.initialize()

    s.setParameter("Problem.segLength", "1")  # cm, only used for the cell volumes
    # the analytic Jacobian of the 1d models assumes the radial factor in the extrusion (pos0 = 1)
    s.setParameter("Problem.useExtrusion", "true")

    # inert soil, needed for the solid phase (no sorption kinetics, no decay)
    s.setParameter("Soil.MolarMass", "0.06008")  # kg/mol
    s.setParameter("Soil.solidDensity", "2650")  # kg/m3
    s.setParameter("Problem.dobioChemicalReaction", "false")
    s.setParameter("Problem.doDecay", "false")
    s.setParameter("Soil.vmax_decay", "0")
    s.setParameter("Soil.CSSmax", "0")
    if buffer_power > 0.:
        s.setParameter("Soil.css1Function", "4")  # linear: sorbed = b * C, as Component.BufferPower in richardsnc
    else:
        s.setParameter("Soil.css1Function", "0")  # no sorption
    s.setParameter("Component.BufferPower", s.dumux_str(float(buffer_power)))
    for i in (2, 3):  # solid components (CSS2, decayed C)
        s.setParameter("Soil.IC.C" + str(i), "0")

    s.setParameter("Soil.BC.dzScaling", "1")  # same boundary distance as richardsnc

    s.setParameter("1.Component.MolarMass", s.dumux_str(molarMass / 1000.))  # kg/mol
    s.setParameter("1.Component.LiquidDiffusionCoefficient", s.dumux_str(float(diffusion)))  # m2/s

    s.setParameter("Newton.EnableAbsoluteResidualCriterion", "True")
    s.setParameter("Newton.MaxAbsoluteResidual", "1.e-10")
    s.setParameter("Newton.SatisfyResidualAndShiftCriterion", "True")
    s.setParameter("Newton.EnableChop", "True")
    s.setParameter("Flux.UpwindWeight", s.dumux_str(float(upwind_weight)))
    s.setParameter("liquidPhase.constantDensity", "True")

    s.createGrid([a_in], [a_out], [n_cells])  # [cm]
    return s


def setICZ_solute(s, c, r):
    """ initial solute concentration [g/cm3 water] at the radii r [cm] (ascending), linear in between """
    s.setParameter("Soil.IC.C1", s.dumux_str([float(x) for x in c2x(c)]))
    s.setParameter("Soil.IC.C1Z", s.dumux_str([r_ / 100. for r_ in r]))  # cm -> m


def setSoluteBC(s, side, type_, value = 0.):
    """ solute BC, side = "Top" (outer) or "Bot" (inner);
        value: constantConcentration [g/cm3 water] (converted to a mole fraction), constantFlux [mol cm-2 day-1] """
    if type_ == constantConcentration:
        value = float(c2x(value))
    s.setParameter("Soil.BC." + side + ".C1Type", str(type_))
    s.setParameter("Soil.BC." + side + ".C1Value", s.dumux_str(float(value)))


def initialize(s, loam, maxDt = -1.):
    s.setVGParameters([loam])
    s.initializeProblem(maxDt = maxDt)
    s.setCriticalPressure(-15000)  # cm pressure head


def run(s, times):
    """ solves from times[0] to times[-1], returns points [cm], heads [cm], concentrations [g/cm3 water] per time,
        the wall time of the solves [s] and the internal time step at the end of each external time step [d] """
    s.ddt = 1.e-5
    points = np.array(s.getDofCoordinates()).ravel()
    heads = [np.array(s.getSolutionHead()).ravel()]
    concs = [x2c(np.array(s.getSolution(1)).ravel())]
    solveTime, ddts = 0., []
    for dt in np.diff(times):
        print("*****", "external time step", dt, " d, simulation time", s.simTime, "d, internal time step", s.ddt, "d")
        start = time.perf_counter()
        s.solve(dt, saveInnerDumuxValues_ = False)
        elapsed = time.perf_counter() - start
        solveTime += elapsed
        ddts.append(s.ddt)
        print(f"Took {elapsed:.3f} seconds, internal time step at the end: {s.ddt:.3e} d")
        heads.append(np.array(s.getSolutionHead()).ravel())
        concs.append(x2c(np.array(s.getSolution(1)).ravel()))
    return points, heads, concs, solveTime, ddts


def simulate(setup, times, **create_args):
    """ runs all methods, setup(s, method) sets the test specific BCs and ICs and calls initialize()
        returns res[method] = (points, heads, concs), timings[method] = (wall time, ddts) """
    res, timings = {}, {}
    for m in methods:
        print("\n" + "#" * 80)
        print(f"# Running {models[m].__name__}: {titles[m]}, mole fractions")
        print("#" * 80 + "\n")
        s = create(m, **create_args)
        setup(s, m)
        points, heads, concs, wall, ddts = run(s, times)
        res[m] = (points, heads, concs)
        timings[m] = (wall, ddts)
    print_timings(timings)
    return res, timings


def print_timings(timings):
    print("\n" + "=" * 80)
    nSteps = len(next(iter(timings.values()))[1])
    print(f"{'model':<28}{'method':<10}{'solve time [s]':>16}" + "".join(f"{f'dt step {k+1} [d]':>16}" for k in range(nSteps)))
    for m, (wall, ddts) in timings.items():
        print(f"{models[m].__name__:<28}{m:<10}{wall:>16.3f}" + "".join(f"{d:>16.3e}" for d in ddts))
    print("=" * 80 + "\n")


def load_comsol(fname):
    """ COMSOL line-graph export (comma or space separated): arc length (cm) from r0, then one column per time
        returns None if the file does not exist """
    fname = os.path.join(_here, fname)
    if not os.path.exists(fname):
        print("COMSOL file not found, plotting dumux only:", fname)
        return None
    with open(fname) as f:
        lines = [l.replace(",", " ") for l in f if not l.startswith("%")]
    return np.loadtxt(lines)


def compare(res, comsol, cols, times, idx, label, a_in = 0.02):
    """ prints the maximal difference to COMSOL (interpolated at the dumux points) for each method and time,
        and between the methods. idx = 1: heads, 2: concentrations """
    print(f"\n{label}: max |dumux - COMSOL| (relative to max |COMSOL|)")
    print(f"{'method':<10}" + "".join(f"{f'{t:g} d':>24}" for t in times))
    out = {}
    for m in res:
        points, vals = res[m][0], res[m][idx]
        row = []
        for i, col in enumerate(cols):
            ref = np.interp(points, comsol[:, 0] + a_in, comsol[:, col])  # arc length -> r
            err = np.max(np.abs(vals[i] - ref))
            row.append((err, err / np.max(np.abs(comsol[:, col]))))
        out[m] = row
        print(f"{m:<10}" + "".join(f"{e:>13.3e} ({r:>7.2%})" for e, r in row))
    if len(res) > 1:
        a, b = list(res)[:2]
        diffs = [np.max(np.abs(res[a][idx][i] - res[b][idx][i])) for i in range(len(times))]
        print(f"{a} vs {b}: " + ", ".join(f"{d:.3e}" for d in diffs))
    return out


def plot_water_tests(res, data_c, data_h, times, comsol_cols, a_in = 0.02):
    """ 2 x n panels: solute concentration (top) and pressure head (bottom) for each method,
        color = time, COMSOL = wide transparent band, dumux = hollow circles """
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    colors = ["tab:blue", "tab:orange", "tab:green"]
    fig, axes = plt.subplots(2, len(res), figsize = (12, 9), sharex = True, sharey = 'row')
    for j, m in enumerate(res):
        points, heads, concs = res[m]
        for ax, vals, comsol in ((axes[0, j], concs, data_c), (axes[1, j], heads, data_h)):
            for i, c in enumerate(colors[:len(times)]):
                if comsol is not None:
                    ax.plot(comsol[:, 0] + a_in, comsol[:, comsol_cols[i]], "-", color = c, lw = 5, alpha = 0.3)
                ax.plot(points, vals[i], "o", color = c, mfc = "none", ms = 6, mew = 1.2, markevery = 2)
            ax.set_xlabel('distance from the root axis (cm)')
        axes[0, j].set_title(titles[m])
    axes[0, 0].set_ylabel('solute concentration (g/cm3)')
    axes[1, 0].set_ylabel('pressure head (cm)')
    time_handles = [Line2D([], [], color = c, lw = 3, label = f"{t:g} days") for t, c in zip(times, colors)]
    method_handles = [Line2D([], [], color = "gray", lw = 5, alpha = 0.3, label = "COMSOL"),
                      Line2D([], [], color = "gray", marker = "o", mfc = "none", ls = "none", label = "dumux 5c (mol)")]
    leg1 = axes[0, -1].legend(handles = time_handles, title = "time", loc = "upper right")
    axes[0, -1].add_artist(leg1)
    axes[0, -1].legend(handles = method_handles, title = "method", loc = "center right")
    return fig


def save_figure(fig, name):
    os.makedirs(os.path.join(_here, "results"), exist_ok = True)
    fname = os.path.join(_here, "results", name + ".png")
    fig.savefig(fname, dpi = 120, bbox_inches = "tight")
    print("figure saved:", fname)
