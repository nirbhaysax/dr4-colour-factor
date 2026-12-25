"""export_reduced.py: small files with everything a reader needs to check the main result without the 320 MB of epoch data (used by verify_paper.py; numpy only).
Per star, after the star's own terms are taken out (src/c1_pf17.py): F (54 x 54, upper triangle, float32) = cross-products of the shared columns -d nu x [field, 20 time blocks] and [field, 7 CCD rows];
b = with the measured positions; p = with the positions predicted by colour_factor_al. Units: c = F^-1 b is a colour factor in mas um, sign of colour_factor_al.
Usage: python src/export_reduced.py rrl|cepheids -> data/derived/reduced_<name>.npz"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
ROOT = Path(__file__).resolve().parent.parent
IU = np.triu_indices(54)


def main(name):
    if name == "rrl":
        z = np.load(ROOT / "data/derived/c1_pf17.npz")
        sid, F, b, p = z["sid"], z["F"], z["b"], z["p"]
    else:
        z = np.load(ROOT / "data/derived/c1_v5b.npz")
        sid, F, b, p = z["sid"], z["F"][:, 0], z["b"][:, 0], z["p"][:, 0]          # conversion "map"
    # c1_pf17 works with cf = -1e3 colour_factor_al and d nu in nm^-1: c(cf units) = -1e3 c(mas um), so F' = 1e6 F, b' = -1e3 b
    out = ROOT / f"data/derived/reduced_{name}.npz"
    np.savez_compressed(out, source_id=sid, F=(1e6 * F.astype(float))[:, IU[0], IU[1]].astype(np.float32), b=(-1e3 * b).astype(np.float64), p=(-1e3 * p).astype(np.float64))
    print(out.name, len(sid), "stars", round(out.stat().st_size / 1e6, 1), "MB")


if __name__ == "__main__":
    main(sys.argv[1])
