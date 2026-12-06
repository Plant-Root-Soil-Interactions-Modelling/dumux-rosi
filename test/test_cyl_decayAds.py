"""
Cylindrical 1D model (axisymmetric, richards5c), dissolved C with Michaelis-Menten decay and dynamic (kinetic) adsorption,
parameters from experimental/fixedPointIter2/inputDataExudate (scenario_setup.getBiochemParam, plantParameters)

components (all in mol C):
    C1  = C_S_W  dissolved exudate          [mol C / cm3 water]
    C2  = CSS2   adsorbed exudate           [mol C / cm3 bulk soil]
    C3  = decayed exudate (CO2)             [mol C / cm3 bulk soil]

equations (as in Richards1P5CProblem::bioChemicalReaction, css1Function 9; CSS1 = 0 for css1Function 9):
    d(theta C1)/dt = div(theta D_eff grad C1) - decay - dtCSS2
    dCSS2/dt       = kads * C1 * (CSSmax - CSS2) - kdes * CSS2           (dtCSS2)
    dC3/dt         = decay = vmax_decay * C1 / (km_decay + C1)
    D_eff = Ds * theta^(7/3) / phi^2 (Millington-Quirk, richards5c default), rates per volume of bulk soil,
    C1 in the rates per volume of water

water: IC = field pressure head of day t0 at depth_IC (inputDataExudate/data/WPfromWC_<soil>.csv), uniform

case "uniform":   static water, C1(0) = 1e-5 mol/cm3 water everywhere, no-flux BCs  -> compared with an ODE solution (scipy),
                  the difference is the time discretization error (first order, decreases 10x with 10x smaller maxDt)
case "exudation": static water, C(0) = 0, constant exudation flux at the root surface
                  (plantParameters.prescribed_exudation at day t0), no flux outside -> C balance
case "water":     as "exudation", plus root water uptake at the root surface (no water flux outside):
                  potential transpiration as in inputDataExudate/evapotranspiration.get_transpiration
                  (ET0.csv * Kc * (1 - exp(-0.45 LAI)), LAI.csv, daily mean, diurnal pattern sinusoidal2 from 6:00 to 18:00),
                  taken up uniformly over the soil depth (root_depth) and per soil volume of the cylinder:
                  q_root = Tpot(t) / root_depth * (a_out^2 - a_in^2) / (2 a_in)  [cm3 water / cm2 root surface / d]
                  the flux is constant over each hour (time step 1 h) -> C and water balance
                  the solutes are not taken up with the water (the solute BC is only the exudation flux)

the profiles of "exudation" and "water" are written to data/dumux_decayAds_<case>_*.txt, the water BC to
data/dumux_decayAds_water_bc.txt for a comparison with COMSOL

both with the mixed (Richards5CCylFoamAna: water analytic, solutes numeric) and the fully analytic Jacobian
(Richards5CCylFoamAnaFull: also the reaction derivatives analytic), so their difference checks the analytic
derivatives of the reaction terms
"""
import os
import sys
import time

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
import pandas as pd

import cyl5c  # sets the paths, models, create(), initialize()



# copied from experimental/fixedPointIter2/inputDataExudate/plantParameters.py
# (importing it needs plantbox.XylemFlux / functional.xylem_flux, which are not needed here)
def SorptionParams(soil_type, sorp):
    kads = [[5100, 581, 185], [867, 98.77, 31.45]]  # cm3 water / mol / d
    kdes = [[74.5, 6.79, 0.12], [74.5, 6.79, 0.12]]  # 1/d
    return {'kads': kads[soil_type][sorp], 'kdes': kdes[soil_type][sorp]}


def DecayParams():
    return {'Vmax': 2.28e-4, 'Km': 20.6}  # mol C / m3 / s, mol C / m3 water


def DiffusionParams(Diff):
    return [1e-11, 1e-10, 1e-9, 1e-8][Diff]  # m2/s


""" scenario (as in scripts/jobs_field/jobs_field.py) """
soil_type = 0  # 0: loam, 1: sand
sorption = "medium"  # low, medium, high
diffusion = "medium"  # low, medium, mediumhigh, high

vg_SPP = {0: [0.1, 0.411, 0.05, 1.389, 441.],  # loam: theta_r, theta_s, alpha [1/cm], n, Ks [cm/d] (scenario_setup.vg_SPP)
          1: [0.038, 0.337, 0.1, 1.459, 1174.]}  # sand
soil = vg_SPP[soil_type]
theta_s = soil[1]

a_in, a_out, n_cells = 0.02, 0.6, 50  # cm (root radius, outer radius of the perirhizal zone)
seg_length = 1.  # cm
t0 = 85  # day of the field simulation at the start (integer: starts at midnight)
# day 85: dry soil (h = -1472 cm, K ~ 1e-4 cm/d) and high transpiration (0.49 cm/d) -> pressure head gradient of
# ~100 cm across the cylinder at midday; on day 60 (h = -372 cm, K ~ 6e-3 cm/d) the head stays almost uniform (~1 cm)
depth_IC = 10  # cm, depth of the field pressure head used as IC (column cm<depth_IC> of WPfromWC_<soil>.csv)
root_depth = 72.  # cm, soil depth over which the transpiration is taken up (field domain, res = 4)
times = [0., 0.5, 1.5, 2.]  # days after t0 (0.5, 1.5: midday, largest head gradient; 2: midnight)
dt_bc = 1. / 24.  # d, the root water uptake is constant over each hour
maxDt = 1. / 240.  # d, implicit Euler: the error to the ODE is first order in dt (~3% with 1/24 d, ~0.3% with 1/240 d)
C0_uniform = 1.e-5  # mol C / cm3 water, IC of the uniform case
cases = ("uniform", "exudation", "water")

data_dir = os.path.join(cyl5c._rosi, "experimental", "fixedPointIter2", "inputDataExudate", "data")
soil_name = {0: "loam", 1: "sand"}[soil_type]


def prescribed_exudation(t):
    """ as plantParameters.prescribed_exudation (ifexu = True), at the root tip [mol C / cm2 root surface / d] """
    exu = {0: [1.11E-05, 1.11E-05, 5.27E-06, 5.27E-06], 1: [1.79E-05, 1.79E-05, 4.14E-06, 4.14E-06]}[soil_type]
    return float(np.interp(t, [0, 42, 63, 98], exu))


def initial_head():
    """ field pressure head [cm] of day t0 at depth_IC, as in scenario_setup.setupOther """
    df = pd.read_csv(os.path.join(data_dir, "WPfromWC_" + soil_name + ".csv"))
    idx_time = np.abs(df["time"].values - t0).argmin()
    return float(df["cm" + str(depth_IC)].values[idx_time])


def potential_transpiration_daily(simtime = 154):
    """ daily mean potential transpiration [cm/d], as in evapotranspiration.get_transpiration (year 2019)
        with Kc_hourly from scenario_setup.getSoilTextureAndShape """
    hours_per_day, k = 24, 0.45
    hours = np.arange(0, 154 * hours_per_day) / hours_per_day
    Kc_hourly = np.interp(hours, [0, 42, 63, 98, 154], [1, 1, 1, 1.2, 1.2])
    et0_hourly = pd.read_csv(os.path.join(data_dir, "ET0.csv"))["ET0_2019"].values[:simtime * hours_per_day]  # cm/d
    etc_hourly = et0_hourly * Kc_hourly[:len(et0_hourly)]
    lai_daily = pd.read_csv(os.path.join(data_dir, "LAI.csv"))[soil_name[0].upper() + "_WT"].values[:simtime]
    tpot_hourly = etc_hourly * (1 - np.exp(-k * np.repeat(lai_daily, hours_per_day)))
    return tpot_hourly.reshape(-1, hours_per_day).mean(axis = 1)


def sinusoidal2(t, dt):
    """ functional.xylem_flux.sinusoidal2: sinusoidal from 6:00 to 18:00, 0 otherwise (integral over one day is 1) """
    return np.maximum(0., np.pi * (np.cos(2 * np.pi * (t - 0.5)) + np.cos(2 * np.pi * ((t + dt) - 0.5))) / 2)


tpot_daily = potential_transpiration_daily()


def root_water_flux(t, dt):
    """ water flux at the root surface [cm/d] (< 0: uptake) over [t, t + dt], t in days after t0 """
    tpot = tpot_daily[int(t0 + t + dt / 2)] * sinusoidal2(t0 + t, dt)  # cm/d (per soil surface)
    return -tpot / root_depth * (a_out ** 2 - a_in ** 2) / (2 * a_in)


h0 = initial_head()  # cm
exudation = prescribed_exudation(t0)  # mol C / cm2 root surface / d

""" parameters, as in scenario_setup.getBiochemParam (doAds = True) """
molarMassC = 12.011  # g/mol
solidDensity = 2650.  # kg/m3
solidMolarMass = 60.08e-3  # kg/mol
idx = {"low": 0, "medium": 1, "high": 2}[sorption]
_sorp = SorptionParams(soil_type, idx)
kads, kdes = _sorp['kads'], _sorp['kdes']  # cm3/mol/d, 1/d
idx_d = {"low": 0, "medium": 1, "mediumhigh": 2, "high": 3}[diffusion]
Ds = DiffusionParams(idx_d)  # m2/s
_decay = DecayParams()
vmax_decay, km_decay = _decay['Vmax'], _decay['Km']  # mol C / m3 / s (used per m3 bulk soil in richards5c), mol C / m3 water
k_clay_silt = {0: 0.67, 1: 0.082}
Qmmax = k_clay_silt[soil_type] * 0.079  # g C / g soil
bulkMassDensity_gpercm3 = solidDensity * (1. - theta_s) * 1000 / 1e6  # g soil / cm3 bulk soil
CSSmax = Qmmax * bulkMassDensity_gpercm3 / molarMassC  # mol C / cm3 bulk soil

molarDensityWat = 1. / 18.  # mol water / cm3 water (constant density)
bulkMolDensity = solidDensity / solidMolarMass * (1. - theta_s) / 1e6  # mol soil / cm3 bulk soil


def x2c(x, i):
    """ mole fraction (mol C / mol water, or / mol soil) -> mol C / cm3 water (i = 1) or / cm3 bulk soil (i = 2, 3) """
    return np.asarray(x) * (molarDensityWat if i == 1 else bulkMolDensity)


def c2x(c, i):
    return np.asarray(c) / (molarDensityWat if i == 1 else bulkMolDensity)


def write_parameters(fname):
    lines = ["# test_cyl_decayAds: parameters (for setting up COMSOL)",
             f"# scenario: soil_type {soil_type} (0 loam, 1 sand), sorption {sorption}, diffusion {diffusion}",
             f"a_in [cm] {a_in}", f"a_out [cm] {a_out}", f"segLength [cm] {seg_length}", f"n_cells [-] {n_cells} (equally spaced)",
             f"van Genuchten theta_r theta_s alpha[1/cm] n Ks[cm/d] {soil}",
             f"initial pressure head (uniform) [cm] {h0}  (WPfromWC_{soil_name}.csv, day {t0}, depth {depth_IC} cm)",
             f"Ds (free water) [m2/s] {Ds}  (effective: Ds * theta^(7/3) / theta_s^2, Millington-Quirk)",
             f"vmax_decay [mol C/m3 bulk soil/s] {vmax_decay}", f"km_decay [mol C/m3 water] {km_decay}",
             f"kads [cm3 water/mol C/d] {kads}", f"kdes [1/d] {kdes}", f"CSSmax [mol C/cm3 bulk soil] {CSSmax}",
             f"uniform case: C1(0) [mol C/cm3 water] {C0_uniform}, CSS2(0) = C3(0) = 0, no flux",
             f"exudation case: static water, C(0) = 0, inner flux [mol C/cm2/d] {exudation} (prescribed_exudation, day {t0}), outer no flux",
             f"water case: as exudation, plus inner water flux q_root(t) [cm/d] (< 0: uptake), constant per hour, "
             f"see dumux_decayAds_water_bc.txt; outer no water flux; no solute uptake",
             f"  q_root = Tpot(t) / {root_depth} cm * (a_out^2 - a_in^2) / (2 a_in), Tpot from ET0.csv, LAI.csv, Kc (day {t0}: "
             f"daily mean {tpot_daily[t0]:.4f} cm/d)",
             f"output times [d] {times}"]
    with open(fname, "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


def setup(s, case):
    """ s from cyl5c.create(), switches the reactions on and sets the IC and BC of the case """
    s.setParameter("Problem.segLength", s.dumux_str(seg_length))
    s.setParameter("Soil.MolarMass", s.dumux_str(solidMolarMass))
    s.setParameter("Soil.solidDensity", s.dumux_str(solidDensity))
    s.setParameter("1.Component.MolarMass", s.dumux_str(molarMassC / 1000.))  # kg/mol
    s.setParameter("1.Component.LiquidDiffusionCoefficient", s.dumux_str(Ds))  # m2/s
    s.setParameter("Problem.dobioChemicalReaction", "true")
    s.setParameter("Problem.doDecay", "true")
    s.setParameter("Problem.reactionExclusive", "false")  # must be false in 1d
    s.setParameter("Soil.css1Function", "9")  # dynamic adsorption, no instantaneous sorption (CSS1 = 0)
    s.setParameter("Soil.vmax_decay", s.dumux_str(vmax_decay))  # mol C / m3 scv / s
    s.setParameter("Soil.km_decay", s.dumux_str(km_decay))  # mol C / m3 water
    s.setParameter("Soil.kads", s.dumux_str(kads))  # cm3/mol/d
    s.setParameter("Soil.kdes", s.dumux_str(kdes))  # 1/d
    s.setParameter("Soil.CSSmax", s.dumux_str(CSSmax))  # mol / cm3 bulk soil

    s.setHomogeneousIC(h0)
    s.setOuterBC("noflux")
    if case == "water":
        s.setInnerBC("fluxCyl", 0.)  # updated every hour in run()
    else:
        s.setInnerBC("noflux")
    c1 = C0_uniform if case == "uniform" else 0.
    s.setParameter("Soil.IC.C1", s.dumux_str(float(c2x(c1, 1))))  # mol/mol water
    s.setParameter("Soil.IC.C2", "0")
    s.setParameter("Soil.IC.C3", "0")
    for side in ("Top", "Bot"):
        for j in (1, 2, 3):
            s.setParameter("Soil.BC." + side + ".C" + str(j) + "Type", str(cyl5c.constantFlux))
            s.setParameter("Soil.BC." + side + ".C" + str(j) + "Value", "0")
    if case in ("exudation", "water"):
        s.setParameter("Soil.BC.Bot.C1Value", s.dumux_str(exudation))  # mol/cm2/d, > 0: into the domain
    cyl5c.initialize(s, soil, maxDt)


def run(s, case, method):
    """ returns points [cm], vols [cm3], C[i][t] (i = 1, 2, 3, units see x2c), theta, total C content [mol],
        heads [cm] per output time, and the water taken up by the root [cm3] until each output time;
        the wall time of the solves [s] and the internal time step at each output time [d] go to timings[case][method] """
    # start with the largest time step: the mixed and analytic Jacobian need different numbers of Newton iterations,
    # so with a ramp up of the time step they would use different time steps (differences ~1e-7 instead of ~1e-14)
    s.ddt = maxDt
    points = np.array(s.getDofCoordinates()).ravel()
    vols = np.array(s.getCellVolumesCyl()).ravel()  # cm3
    C = {i: [] for i in (1, 2, 3)}
    theta, total, heads, uptake = [], [], [], [0.]

    def store():
        heads.append(np.array(s.getSolutionHead()).ravel())
        th = np.array(s.getWaterContent()).ravel()
        theta.append(th)
        for i in (1, 2, 3):
            C[i].append(x2c(np.array(s.getSolution(i)).ravel(), i))
        total.append([np.sum(th * C[1][-1] * vols), np.sum(C[2][-1] * vols), np.sum(C[3][-1] * vols)])

    store()
    t, up = 0., 0.
    solveTime, ddts = 0., []
    for t_out in times[1:]:
        start = time.perf_counter()
        if case == "water":
            n = int(round((t_out - t) / dt_bc))
            for _ in range(n):
                q = root_water_flux(t, dt_bc)  # cm/d
                s.setInnerFluxCyl(q)
                s.solve(dt_bc, saveInnerDumuxValues_ = False)
                up += -q * 2 * np.pi * a_in * seg_length * dt_bc  # cm3
                t += dt_bc
        else:
            s.solve(t_out - t, saveInnerDumuxValues_ = False)
            t = t_out
        elapsed = time.perf_counter() - start
        solveTime += elapsed
        ddts.append(s.ddt)
        print(f"t = {s.simTime:g} d, took {elapsed:.3f} seconds, internal time step {s.ddt:.3e} d")
        store()
        uptake.append(up)
    timings.setdefault(case, {})[method] = (solveTime, ddts)
    return points, vols, C, theta, np.array(total), heads, np.array(uptake)


def ode_reference(theta, t_eval):
    """ uniform case: the same equations without diffusion, in mol / m3 and s """
    kads_ = kads / 86400. / 1e6  # m3/mol/s
    kdes_ = kdes / 86400.  # 1/s
    CSSmax_ = CSSmax * 1e6  # mol/m3

    def rhs(t, y):
        c, css2, dec = y
        decay = vmax_decay * c / (km_decay + c)
        dtcss2 = kads_ * c * (CSSmax_ - css2) - kdes_ * css2
        return [(-decay - dtcss2) / theta, dtcss2, decay]

    sol = solve_ivp(rhs, (0., t_eval[-1] * 86400.), [C0_uniform * 1e6, 0., 0.], t_eval = np.array(t_eval) * 86400.,
                    method = "Radau", rtol = 1e-10, atol = 1e-14)
    return sol.y / 1e6  # mol/cm3 water, mol/cm3 bulk soil


names = {1: "C1 [mol C/cm3 water]", 2: "CSS2 [mol C/cm3 soil]", 3: "decayed C [mol C/cm3 soil]"}
os.makedirs(os.path.join(cyl5c._here, "results"), exist_ok = True)
write_parameters(os.path.join(cyl5c._here, "data", "dumux_decayAds_parameters.txt"))

res, timings = {}, {}
print(f"\ninitial head {h0:.2f} cm, exudation {exudation:.3e} mol/cm2/d, Tpot(day {t0}) {tpot_daily[t0]:.4f} cm/d")
for case in cases:
    for m in cyl5c.methods:
        print("\n" + "#" * 80 + f"\n# {case}: {cyl5c.models[m].__name__} ({cyl5c.titles[m]})\n" + "#" * 80)
        s = cyl5c.create(m, a_in = a_in, a_out = a_out, n_cells = n_cells, diffusion = Ds, upwind_weight = 1.)
        setup(s, case)
        res[case, m] = run(s, case, m)

print("\n" + "=" * 80)
""" mixed vs analytic Jacobian """
for case in cases:
    a, b = res[case, "mixed"][2], res[case, "analytic"][2]
    ha, hb = res[case, "mixed"][5][-1], res[case, "analytic"][5][-1]
    print(f"{case}: max |mixed - analytic| / max |analytic| (last time): " +
          ", ".join(f"C{i} {np.max(np.abs(a[i][-1] - b[i][-1])) / max(np.max(np.abs(b[i][-1])), 1e-30):.2e}" for i in (1, 2, 3)) +
          f", head {np.max(np.abs(ha - hb)) / np.max(np.abs(hb)):.2e}")

""" uniform case vs ODE """
for m in cyl5c.methods:
    points, vols, C, theta, total, heads, uptake = res["uniform", m]
    th = theta[0].mean()
    ref = ode_reference(th, times)
    print(f"\nuniform, {m}: theta = {th:.6f} (spread {np.ptp(theta[0]):.1e}), relative error to the ODE (max over cells)")
    print(f"{'t [d]':>8}" + "".join(f"{names[i]:>32}" for i in (1, 2, 3)))
    for k, t in enumerate(times):
        row = [np.max(np.abs(C[i][k] - ref[i - 1, k])) / max(abs(ref[i - 1, k]), 1e-30) if ref[i - 1, k] != 0 else
               np.max(np.abs(C[i][k])) for i in (1, 2, 3)]
        print(f"{t:>8g}" + "".join(f"{r:>32.3e}" for r in row))
    print(f"C balance: total C [mol] {total.sum(axis = 1)}")

""" exudation and water cases: C balance, water balance """
for case in ("exudation", "water"):
    for m in cyl5c.methods:
        points, vols, C, theta, total, heads, uptake = res[case, m]
        inflow = exudation * 2 * np.pi * a_in * seg_length * np.array(times)  # mol
        print(f"\n{case}, {m}: dissolved / adsorbed / decayed / total / exuded [mol]")
        for k, t in enumerate(times):
            tot = total[k].sum()
            err = (tot - inflow[k]) / inflow[k] if inflow[k] > 0 else tot
            print(f"t = {t:>4g} d: " + " ".join(f"{v:.4e}" for v in total[k]) + f"  {tot:.4e}  {inflow[k]:.4e}  (rel. error {err:.2e})")
        print(f"{case}, {m}: water volume [cm3] / change / root uptake [cm3], min / max head [cm]")
        w0 = np.sum(theta[0] * vols)
        for k, t in enumerate(times):
            w = np.sum(theta[k] * vols)
            err = (w0 - w - uptake[k]) / uptake[k] if uptake[k] > 0 else w0 - w
            print(f"t = {t:>4g} d: {w:.6e} {w - w0:.4e} {-uptake[k]:.4e} (rel. error {err:.2e}),"
                  f" {heads[k].min():.2f} / {heads[k].max():.2f}")

""" data files for COMSOL: r [cm], then one column per time """
for case in ("exudation", "water"):
    for m in cyl5c.methods:
        points, vols, C, theta, total, heads, uptake = res[case, m]
        for i, short in ((1, "C1"), (2, "CSS2"), (3, "decay")):
            fname = os.path.join(cyl5c._here, "data", f"dumux_decayAds_{case}_{short}_{m}.txt")
            header = f"r [cm], {names[i]} at t = " + ", ".join(f"{t:g}" for t in times) + " d"
            np.savetxt(fname, np.column_stack([points] + C[i]), header = header)
        if case == "water":
            fname = os.path.join(cyl5c._here, "data", f"dumux_decayAds_water_head_{m}.txt")
            header = "r [cm], pressure head [cm] at t = " + ", ".join(f"{t:g}" for t in times) + " d"
            np.savetxt(fname, np.column_stack([points] + heads), header = header)
t_bc = np.arange(0., times[-1] - 1e-12, dt_bc)
np.savetxt(os.path.join(cyl5c._here, "data", "dumux_decayAds_water_bc.txt"),
           np.column_stack([t_bc, t_bc + dt_bc, [root_water_flux(t, dt_bc) for t in t_bc]]),
           header = f"water case, root surface water flux (< 0: uptake), constant over [t_start, t_end], t in days after day {t0}\n"
                    "t_start [d], t_end [d], q_root [cm/d]")
print("\ndata written to", os.path.join(cyl5c._here, "data", "dumux_decayAds_*.txt"))

""" runtime: wall time of the solves and internal time step at each output time """
print("\n" + "#" * 80 + "\n# runtime comparison (mixed vs analytic Jacobian)\n" + "#" * 80)
for case in cases:
    print(f"\nruntime, case {case}:", end = "")
    cyl5c.print_timings(timings[case])
sys.stdout.flush()

""" figure: rows uniform / exudation / water, columns C1 / CSS2 / decayed C / pressure head """
colors = ["k", "tab:blue", "tab:orange", "tab:green"]
fig, axes = plt.subplots(3, 4, figsize = (19, 12))
tt = np.linspace(0, times[-1], 200)
ref = ode_reference(res["uniform", "mixed"][3][0].mean(), tt)
for j, i in enumerate((1, 2, 3)):
    ax = axes[0, j]  # uniform: time series vs ODE
    ax.plot(tt, ref[i - 1], "k-", lw = 5, alpha = 0.3, label = "ODE")
    for m, mk in zip(cyl5c.methods, ("o", "x")):
        C = res["uniform", m][2]
        ax.plot(times, [c.mean() for c in C[i]], mk, ms = 8, mfc = "none", label = m)
    ax.set_title("uniform: " + names[i])
    ax.set_xlabel("time (d)")
    ax.legend()
for row, case in ((1, "exudation"), (2, "water")):
    for j, i in enumerate((1, 2, 3, 0)):
        ax = axes[row, j]  # profiles
        for m, mk in zip(cyl5c.methods, ("-", "o")):
            points, vols, C, theta, total, heads, uptake = res[case, m]
            vals = heads if i == 0 else C[i]
            for k, t in enumerate(times):
                if k == 0 and i != 0:
                    continue
                ax.plot(points, vals[k], mk, color = colors[k], mfc = "none", ms = 4, markevery = 2,
                        label = f"{m}, {t:g} d" if j == 0 or (i == 0 and k == 0) else None)
        ax.set_title(f"{case}: " + (names[i] if i else "pressure head [cm]"))
        ax.set_xlabel("distance from the root axis (cm)")
        ax.set_xscale("log")
    axes[row, 0].legend(fontsize = 8)
ax = axes[0, 3]  # water BC
t_fine = np.arange(0., times[-1], dt_bc)
ax.step(t_fine, [root_water_flux(t, dt_bc) for t in t_fine], where = "post")
ax.set_title(f"water case: root surface flux [cm/d] (day {t0}+)")
ax.set_xlabel("time (d)")
fig.tight_layout()
cyl5c.save_figure(fig, "test_cyl_decayAds")
plt.show()
