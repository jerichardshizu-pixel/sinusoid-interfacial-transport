"""Per-facet open-area fraction phi_face of the fenestrated wall, Eq. (1); one table per fenestration state.

Inputs: wall_faces.csv (face, xc, yc, zc, area of the lumen-side wall faces), axis.yaml (vessel axis, s = 0 at the
inlet), confluence_mask.yaml (s-intervals of vessel confluences).
Output: phi/phi_<state>.csv (xc, yc, zc, phi), read by load_phi in wall_dipole.c.
"""
import pathlib

import numpy as np
import yaml
from scipy.spatial import cKDTree
from scipy.stats import poisson

DATA = pathlib.Path(__file__).resolve().parent
OUT = DATA / "phi"
SEED = 20261107
STATES = {"healthy": (1.0, 99e-9, 1.0), "defenestrated": (0.05, 99e-9, 1.0)}
for p in (5, 10, 20, 50, 80, 100):
    for d in (99, 115, 140):
        if (p, d) != (5, 99) and (p, d) != (100, 99):
            STATES[f"p{p}_d{d}"] = (p / 100.0, d * 1e-9, (99.0 / d) ** 2)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    w = np.genfromtxt(DATA / "wall_faces.csv", delimiter=",", names=True)
    w = w[np.argsort(w["face"])]
    xyz = np.column_stack([w["xc"], w["yc"], w["zc"]])
    A = w["area"]
    ax = yaml.safe_load((DATA / "axis.yaml").read_text())["axis"]
    S = np.asarray(ax["s"])
    L = S[-1]
    _, k = cKDTree(np.column_stack([ax["x"], ax["y"], ax["z"]])).query(xyz)
    s = S[k]
    # Fenestrae are assumed absent at vessel confluences.
    no_fen = np.zeros(len(s), bool)
    for r in yaml.safe_load((DATA / "confluence_mask.yaml").read_text())["ranges"]:
        no_fen |= (s >= r["s_lo"]) & (s <= r["s_hi"])
    n_A = (12.0 + 4.0 * s / L) * 1e12                              # healthy n_A [m^-2]
    u = np.random.default_rng(SEED).random(len(s))
    for name, (p, d, fac) in STATES.items():
        lam = p * n_A * fac
        n = poisson.ppf(u, lam * A).astype(int)                    # n_f ~ Poisson(n_A A_f)
        n[no_fen] = 0
        phi = 1.0 - (1.0 - np.pi * d * d / 4.0 / A) ** n           # Eq. (1)
        np.savetxt(OUT / f"phi_{name}.csv", np.column_stack([xyz, phi]), delimiter=",",
                   fmt=["%.12e"] * 3 + ["%.9e"], header=f"# state={name} d={d:.6e}\nxc,yc,zc,phi", comments="")


if __name__ == "__main__":
    main()
