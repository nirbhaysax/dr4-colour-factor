"""PF15 add-on, written AFTER the result (not in the plan, never decides).
Fig. B.3 does not say which line is which CCD. For a one-variable fit, leaving out A changes g by cov(A, C) / var(C), whose size cannot
exceed SD(A) / SD(C), whatever the CCD order. SD(A): over all CCDs and time blocks, weighted by block length. SD(C): within-star SD of
the transit-mean colour_factor_al (results/c1_pf14_noise.json). Rough: the real fit has more terms than one.
Run: python src/c1_pf15_bound.py -> results/c1_pf15_bound.json"""
import csv, json, math, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
rows = list(csv.DictReader(open(os.path.join(R, "data/derived/c1_pf15_b3.csv"))))
n = json.load(open(os.path.join(R, "results/c1_pf14_noise.json")))
out = {}
for part, w in (("wc0g0", 1), ("wc1", 2), ("wc2", 3)):
    for f in (1, 2):
        a = [(float(r["coef"]), float(r["obmt1"]) - float(r["obmt0"])) for r in rows if r["part"] == part and int(float(r["fov"])) == f]
        W = sum(d for _, d in a); m = sum(c * d for c, d in a) / W
        sa = math.sqrt(sum(d * (c - m) ** 2 for c, d in a) / W)
        out[f"c1_pf15_bound_{part}_fov{f}"] = sa / n[f"c1_pf14_fov{f}_wc{w}_sd_within"]
json.dump(out, open(os.path.join(R, "results/c1_pf15_bound.json"), "w"), indent=1)
print({k: round(v, 2) for k, v in out.items()})
