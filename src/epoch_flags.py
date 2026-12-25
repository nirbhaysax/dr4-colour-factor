"""epoch_flags.py: DR4 epoch flag decoding and the clean-epoch rule (review 002 round 2, MAJOR 2).

Sources for the bit meanings (no official bit table was reachable from here):
- ESA gaiasupdate 1.1.2, src/gaiasupdate/utils.py (decode tables for ccd_proc_flags and
  transit_acq_flags, from the archive data model).
- arXiv:2612.06217 (DR4 microlensing black holes), Sect. 2.1: CCD fit-result code = bits 0-3, codes 0
  (Success), 4 (MaximumIterationExceeded) and 9 (Odd LSF/PSF Success) usable; bit 5 = result not
  available; bit 10 = all samples in the window discarded; transit_proc_flags bit 15 = attitude issues;
  transit_proc_flags bits 4-6 = bias-strategy result, 0 = UNDEFINED/FAILURE.
- arXiv:2612.10109 (DR4 OB + black hole binaries), Sect. 2.4: an AF CCD's photometry is used when
  phot_ccd_proc_flags = 0 and the flux is finite and positive; at least 4 good AF CCDs per transit.
Array layout of phot_ccd_proc_flags (12 entries: SM, AF1-AF9, BP, RP) is inferred from the data
(the last two carry large BP/RP-type values); stated as an assumption.

Clean-epoch rule (fixed before any kill-test sample data; QUESTION.md amendment 2026-12-15c):
  transit kept if: transit_proc_flags bit 15 unset; bias-strategy bits 4-6 != 0; obs_time_bary_corr
  finite; multipeak and blended both False.
  astrometric AF CCD kept if: used_by_agis_al; fit-result code in {0, 4, 9}; bits 5 and 10 unset.
  photometric transit kept if: g_flux finite and > 0; >= 4 AF CCDs with phot_ccd_proc_flags == 0.
"""
import numpy as np
import pandas as pd

CCD_PROC_FLAGS = {  # gaiasupdate utils.ccd_proc_flags_decode_dict
    0x000F: "IPD problem (fit-result code, bits 0-3; 0 = success)",
    0x0010: "IPD non nominal (reduced window area)", 0x0020: "IPD not available",
    0x0040: "Cosmetic issue", 0x0080: "Cosmic removed", 0x0100: "Saturation removed",
    0x0200: "Part of window discarded", 0x0400: "No window", 0x0800: "Non-success InitialCentroid",
    0x1000: "Odd Background found", 0x2000: "fall-back to lower Bias Mitigation mode",
    0x4000: "non-target source removed", 0x8000: "LSF/PSF observation/source parameters clamped"}
TRANSIT_ACQ_FLAGS = {  # gaiasupdate utils.transit_acquisition_flags_decode_dict
    0x2000: "Active Centring Inhibited", 0x1000: "Trimmed AF", 0x0180: "xpOffset",
    0x0040: "2D AF windows", 0x0020: "Truncated or trimmed AF",
    0x0010: "Truncated AF with full (nominal, non-trimmed) geometry"}
GOOD_FIT_CODES = (0, 4, 9)
MIN_GOOD_AF_PHOT = 4


def decode(value, table):
    return [name for mask, name in table.items() if int(value) & mask]


def ccd_ok(ccd_flag):
    f = np.asarray(ccd_flag, dtype=np.int64)
    return np.isin(f & 0xF, GOOD_FIT_CODES) & ((f & (1 << 5)) == 0) & ((f & (1 << 10)) == 0)


def transit_ok(transit_proc_flags, bary_corr, multipeak, blended):
    t = np.asarray(transit_proc_flags, dtype=np.int64)
    truthy = ("true", "t", "1", "1.0", "yes")
    mp = pd.Series(multipeak).astype(str).str.strip().str.lower().isin(truthy).to_numpy()
    bl = pd.Series(blended).astype(str).str.strip().str.lower().isin(truthy).to_numpy()
    return (((t >> 15) & 1) == 0) & (((t >> 4) & 7) != 0) & np.isfinite(np.asarray(bary_corr, float)) & ~mp & ~bl


def parse_int_array(s):
    if not isinstance(s, str):
        return np.array([], dtype=np.int64)
    out = []
    for x in s.strip("()[] ").split(","):
        try:
            out.append(int(float(x)))
        except ValueError:
            out.append(-1)                      # missing -> treated as bad
    return np.array(out, dtype=np.int64)


def clean_flux(ph, ok_transits=None):
    """Epoch photometry (DataFrame indexed by transit_id) -> cleaned G flux Series.
    ok_transits: transit_ids that pass the astrometric transit rule (transit_ok in pc1_refit.ccd_table);
    when given, the flux is restricted to them, so sample cut 4 (Q95/Q5) sees only fully clean transits
    (amendment d; review 002 r3 finding 5). Always pass it outside a fit."""
    good_af = ph["phot_ccd_proc_flags"].apply(lambda s: int((parse_int_array(s)[1:10] == 0).sum()))
    ok = np.isfinite(ph["g_flux"]) & (ph["g_flux"] > 0) & (good_af >= MIN_GOOD_AF_PHOT)
    if "transit_proc_flags" in ph:
        t = ph["transit_proc_flags"].astype("int64").to_numpy()
        ok &= (((t >> 15) & 1) == 0) & (((t >> 4) & 7) != 0)
    if ok_transits is not None:
        ok &= ph.index.isin(np.asarray(ok_transits))
    return ph.loc[ok, "g_flux"].astype(float)


XP_COSMIC_BIT = 0x80     # phot_ccd_proc_flags entries 10 (BP) and 11 (RP): "cosmic removed" in the AF decoding table


XP_BIT6 = 0x40      # set on 7-11% of pilot colour transits; mildly worse colours (LOG 2026-12-16 15:35); sensitivity only


def colour_ok(ph, extra_bits=0):
    """Epoch photometry (indexed by transit_id) -> boolean Series: the transit's BP-RP colour is usable.
    Rule (review 003 finding 1; empirical, pilot data, LOG 2026-12-16): the BP/RP entries of phot_ccd_proc_flags are never
    0 (0xE00 is the usual value), so "flag == 0" cannot be the rule; bit 0x80 set in the BP or RP entry marks bad colours
    (RP: median |z| 13-15 about the colour-vs-G relation, vs 0.5 otherwise). Those transits are dropped from the colour
    only (G flux and astrometry are unaffected). Missing entries count as bad. extra_bits: further bits of the BP/RP
    entries that also mark a colour bad (sensitivity tests, e.g. XP_BIT6; review 003 round 2)."""
    def bad(s):
        a = parse_int_array(s)
        if len(a) < 12:
            return True
        bits = XP_COSMIC_BIT | extra_bits
        return bool((a[10] & bits) or (a[11] & bits) or a[10] < 0 or a[11] < 0)
    return ~ph["phot_ccd_proc_flags"].apply(bad).astype(bool)
