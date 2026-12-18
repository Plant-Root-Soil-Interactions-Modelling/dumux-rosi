"""
Maize root system (CPlantBox, modelparameter/structural/rootsystem/maize.xml) grown for 140 days,
compared to the root system of scenario 2 in Jorda et al. (2021), Environ Sci Pollut Res 28:55678-55689:
  - soil domain 75 x 15 x 145 cm (one plant, periodic in x and y)
  - root length density "about 0.1 cm cm-3", uniform with depth, rooting depth 100 cm by 89 days after planting
  - first and second order laterals only

Writes (in python/maize140/):
  - maize_<day>d.vtp: root system (not periodic), maize_<day>d_periodic.vtp: mapped into the 75 x 15 cm domain
  - rld_profiles.txt: root length density [cm cm-3] per 1 cm layer for the output days
  - rld.png: RLD profiles and total length over time

run: PYTHONPATH=<CPlantBox>/src python3 maize_rld.py [xml file]
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import plantbox as pb

here = os.path.dirname(os.path.abspath(__file__))
cplantbox = os.path.abspath(os.path.join(here, "../../../../CPlantBox"))
xml = sys.argv[1] if len(sys.argv) > 1 else os.path.join(cplantbox, "modelparameter/structural/rootsystem/maize.xml")
out = os.path.join(here, "maize140")
os.makedirs(out, exist_ok=True)

Lx, Ly, Lz = 75., 15., 145.  # soil domain [cm] (Jorda et al. 2021, scenario 2)
days = [20, 40, 60, 89, 100, 120, 140]

plant = pb.Plant()
plant.readParameters(xml)
plant.setSeed(1)  # same root system in each run
plant.initialize(False)

t = 0.
profiles = []
z = np.linspace(-0.5, -Lz + 0.5, int(Lz))  # layer centres [cm]
print(f"{'day':>5} {'length [cm]':>12} {'depth [cm]':>11} {'segments':>9} {'RLD 0-100 cm':>13} {'RLD 0-145 cm':>13} {'RLD 0-depth':>12}")
for d in days:
    plant.simulate(d - t, False)
    t = d
    ana = pb.SegmentAnalyser(plant)
    length = np.sum(ana.getParameter("length"))
    nodes = np.array([[n.x, n.y, n.z] for n in ana.nodes])
    depth = -np.min(nodes[:, 2])
    ana.write(os.path.join(out, f"maize_{d}d.vtp"))
    anap = pb.SegmentAnalyser(plant)
    anap.mapPeriodic(Lx, Ly)
    anap.write(os.path.join(out, f"maize_{d}d_periodic.vtp"))
    rl = np.array(anap.distribution("length", 0., -Lz, int(Lz), True))  # root length per 1 cm layer [cm]
    rld = rl / (Lx * Ly * 1.)  # [cm cm-3]
    profiles.append(rld)
    dz = max(depth, 1.)
    print(f"{d:5d} {length:12.1f} {depth:11.1f} {len(ana.segments):9d} {np.sum(rl[:100]) / (Lx * Ly * 100):13.4f} "
          f"{length / (Lx * Ly * Lz):13.4f} {length / (Lx * Ly * dz):12.4f}")

    # root length per root type (subType)
    if d == days[-1]:
        st = np.array(ana.getParameter("subType"))
        ln = np.array(ana.getParameter("length"))
        for s in np.unique(st):
            print(f"      subType {int(s)}: {np.sum(ln[st == s]):10.1f} cm")

np.savetxt(os.path.join(out, "rld_profiles.txt"), np.column_stack([z] + profiles),
           header="z [cm], RLD [cm cm-3] at days " + " ".join(str(d) for d in days))

fig, ax = plt.subplots(1, 2, figsize=(10, 6))
for d, p in zip(days, profiles):
    ax[0].plot(p, z, label=f"{d} d")
ax[0].axvline(0.1, color="k", ls="--", label="0.1 cm cm$^{-3}$ (Jorda et al. 2021)")
ax[0].set_xlabel("root length density [cm cm$^{-3}$]")
ax[0].set_ylabel("z [cm]")
ax[0].legend()
ax[1].bar([str(d) for d in days], [np.sum(p) * Lx * Ly / 100. for p in profiles])
ax[1].set_xlabel("days after planting")
ax[1].set_ylabel("total root length [m]")
fig.tight_layout()
fig.savefig(os.path.join(out, "rld.png"), dpi=120)
print("written to", os.path.abspath(out))
