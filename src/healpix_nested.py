"""healpix_nested.py: HEALPix NESTED pixel numbers and a small-cone pixel list, numpy only (no astropy), so the
fetch scripts run on Nirbhay's laptop Python. Same convention as Gaia source_id: source_id // 2**35 is the level-12
nested pixel. Checked against astropy_healpix in LOG.md (2026-12-17).
"""
import numpy as np


def _spread(v):
    """Interleave: bit k of v goes to bit 2k."""
    v = np.asarray(v, dtype=np.int64)
    out = np.zeros_like(v)
    for k in range(30):
        out |= ((v >> k) & 1) << (2 * k)
    return out


def ang2pix_nest(nside, ra_deg, dec_deg):
    ra, dec = np.atleast_1d(np.asarray(ra_deg, float)), np.atleast_1d(np.asarray(dec_deg, float))
    z, za = np.sin(np.deg2rad(dec)), np.abs(np.sin(np.deg2rad(dec)))
    tt = (np.deg2rad(ra) / (0.5 * np.pi)) % 4.0
    face = np.zeros(len(ra), np.int64)
    ix = np.zeros(len(ra), np.int64)
    iy = np.zeros(len(ra), np.int64)
    eq = za <= 2.0 / 3.0
    # equatorial region
    t1 = nside * (0.5 + tt[eq])
    t2 = nside * z[eq] * 0.75
    jp, jm = (t1 - t2).astype(np.int64), (t1 + t2).astype(np.int64)
    ifp, ifm = jp // nside, jm // nside
    face[eq] = np.where(ifp == ifm, ifp | 4, np.where(ifp < ifm, ifp, ifm + 8))
    ix[eq] = jm & (nside - 1)
    iy[eq] = nside - (jp & (nside - 1)) - 1
    # polar caps
    pc = ~eq
    ntt = np.minimum(3, tt[pc].astype(np.int64))
    tp = tt[pc] - ntt
    tmp = nside * np.sqrt(3.0 * (1.0 - za[pc]))
    jp = np.minimum((tp * tmp).astype(np.int64), nside - 1)
    jm = np.minimum(((1.0 - tp) * tmp).astype(np.int64), nside - 1)
    north = z[pc] >= 0
    face[pc] = np.where(north, ntt, ntt + 8)
    ix[pc] = np.where(north, nside - jm - 1, jp)
    iy[pc] = np.where(north, nside - jp - 1, jm)
    return face * nside * nside + _spread(ix) + 2 * _spread(iy)


def cone_pixels(ra_deg, dec_deg, radius_as, level=12, n_ring=72):
    """Nested pixels touching a small cone: the centre plus points on rings at 0.5, 1 and 1.5 x radius (the extra
    margin only adds pixels, i.e. rows to filter by separation; it cannot lose a source)."""
    pts_ra, pts_dec = [float(ra_deg)], [float(dec_deg)]
    d0 = np.deg2rad(dec_deg)
    for f in (0.5, 1.0, 1.5):
        r = np.deg2rad(f * radius_as / 3600.0)
        th = np.linspace(0, 2 * np.pi, n_ring, endpoint=False)
        dec = np.arcsin(np.sin(d0) * np.cos(r) + np.cos(d0) * np.sin(r) * np.cos(th))
        dra = np.arctan2(np.sin(th) * np.sin(r) * np.cos(d0), np.cos(r) - np.sin(d0) * np.sin(dec))
        pts_ra += list((ra_deg + np.rad2deg(dra)) % 360.0)
        pts_dec += list(np.rad2deg(dec))
    return sorted(set(ang2pix_nest(2 ** level, pts_ra, pts_dec).tolist()))
