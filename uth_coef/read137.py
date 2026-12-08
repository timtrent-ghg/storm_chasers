"""Reader for the NWP SAF ECMWF 137-level diverse profile database (Eresmaa & McNally 2014).

Record layout follows readsaf137.f90 shipped with the data.
"""
import re
import numpy as np

NLEV = 137
ATM_NAMES = ["t", "q", "o3", "cc", "clw", "ciw", "rain", "snow", "w"]
SFC1 = ["lnpsurf", "z0", "tsurf", "t2m", "td2m", "u10", "v10", "stratrsrf", "convrsrf",
        "snowsurf", "lsm", "lat", "lon"]


def ab_coefs(f90):
    """Hybrid coefficients aam (Pa) and bbm from the DATA statements in readsaf137.f90."""
    s = open(f90).read()
    out = []
    for name in ("aam", "bbm"):
        block = re.search(r"data\s+%s\s*/(.*?)/" % name, s, re.S | re.I).group(1)
        block = re.sub(r"!.*", "", block).replace("&", " ")
        out.append(np.array([float(x) for x in re.findall(r"[-+0-9.]+(?:[eEdD][-+]?\d+)?", block.replace("d", "e").replace("D", "e"))]))
    return out


def read_atm(path):
    rows = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            vals = np.array([float(line[i * 14:i * 14 + 13]) for i in range(1246)])
            tail = line[1246 * 14:]
            ints = [int(x) for x in tail.split()]   # i5,3i3,i8,i5 (gpoint is i8 in the files)
            rows.append((vals, ints))
    v = np.array([r[0] for r in rows]); ii = np.array([r[1] for r in rows])
    d = {n: v[:, k * NLEV:(k + 1) * NLEV] for k, n in enumerate(ATM_NAMES)}
    for k, n in enumerate(SFC1):
        d[n] = v[:, 9 * NLEV + k]
    for k, n in enumerate(["year", "month", "day", "step", "gpoint", "index"]):
        d[n] = ii[:, k]
    return d


def pressures(d, aam, bbm):
    """Full-level and half-level pressure (Pa), top to bottom."""
    ps = np.exp(d["lnpsurf"])[:, None]
    ph = aam[None, :] + bbm[None, :] * ps
    return 0.5 * (ph[:, 1:] + ph[:, :-1]), ph
