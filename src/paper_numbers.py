"""paper_numbers.py: every number offered in paper/overleaf/main.tex, copied by code from results/*.json (standard library only).
Writes results/paper_numbers.json and paper/overleaf/numbers.tex.   --check compares the files on disk with the sources (exit 1 on a difference).
Numbers of the Cepheid test are added after src/c1_v5c.py summary has run."""
import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
R = lambda f: json.loads((ROOT / f"results/{f}.json").read_text(encoding="utf-8"))


def mean(x):
    return sum(x) / len(x)


def var(x):
    return mean([(q - mean(x)) ** 2 for q in x])


def explained(m, c):
    """share of the variance of m that c explains without any scaling; the level is free (it cannot be measured)."""
    return 1 - var([a - b for a, b in zip(m, c)]) / var(m)


def corr(x, y):
    return mean([(a - mean(x)) * (b - mean(y)) for a, b in zip(x, y)]) / math.sqrt(var(x) * var(y))


def build():
    b, p, j, s, i = R("c1_pf17b"), R("c1_pf17"), R("c1_pf16"), R("c1_v5c_standin"), R("c1_impact_pf17b")      # impact: true shift = the measured pattern (time and rows)
    val = lambda x: x["value"] if isinstance(x, dict) else x
    pm = lambda x, e, d: rf"\ensuremath{{{x:.{d}f} \pm {e:.{d}f}}}"
    o = {"nStars": (str(p["c1_pf17_n_stars"]), "RR Lyrae stars in the fit", "c1_pf17"),
         "nBlocks": (str(len(b["c1_pf17b_time1_column"])), "time blocks per field", "c1_pf17b")}
    ed = p["c1_pf17_block_edges"]
    o["blockLen"] = (f"{(ed[1] - ed[0]) * 12:.1f}", "length of a block, months", "c1_pf17")
    for v, n, w in ((1, "Pre", "preceding field"), (2, "Fol", "following field")):
        g = lambda k: b[f"c1_pf17b_time{v}_{k}"]
        o["chiEqual" + n] = (f"{g('chi_right'):.0f}", f"chi2 for 'measured = column', {w}, {g('dof')} degrees of freedom", "c1_pf17b")
        o["chiScaled" + n] = (f"{g('chi_scaled'):.0f}", f"chi2 for 'measured = one number x column', {w}, {g('dof') - 1} degrees of freedom", "c1_pf17b")
        o["chiFlat" + n] = (f"{g('chi_flat'):.0f}", f"chi2 for 'the factor does not change', {w}, {g('dof')} degrees of freedom", "c1_pf17b")
        o["best" + n] = (pm(g("g"), g("g_err"), 2), f"best single multiple of the column, {w} (it does NOT fit well)", "c1_pf17b")
        o["nOff" + n] = (str(g("n_off")), f"blocks more than 3 sigma from the scaled column, {w}", "c1_pf17b")
        d = math.sqrt(sum((a - c) ** 2 for a, c in zip(g("measured"), g("column"))) / len(g("column")))
        o["rms" + n] = (f"{d:.2f}", f"rms difference measured - column, {w}, mas um", "c1_pf17b")
        o["uas" + n] = (f"{1e3 * d * p['c1_pf17_sd_dnu_median']:.0f}", f"the same as a shift for the median star's rms colour change, {w}, micro-arcsec", "c1_pf17b, c1_pf17")
        o["spikeM" + n] = (f"{g('measured')[2]:.1f}", f"measured change in the early-2015 block (2015.10-2015.38), {w}, mas um", "c1_pf17b")
        o["spikeC" + n] = (f"{g('column')[2]:.1f}", f"the column's change in the same block, {w}, mas um", "c1_pf17b")
        o["mean" + n] = (pm(j[f"c1_pf16_g_t{v}"], j[f"c1_pf16_jack10_{v}"], 2), f"average scale over DR4, {w}, error from leaving out time blocks", "c1_pf16")
        o["faint" + n] = (pm(s[f"c1_v5c_s_map{v}"], s[f"c1_v5c_e_map{v}"], 2), f"mismatch of stars with 14.5 <= G < 17 relative to the other stars, {w} (1 = same)", "c1_v5c_standin")
        o["agis" + n] = (f"{R('c1_pf15_prediction')[f'c1_pf15_pred{v}_all']:.2f}", f"average scale expected if only the AGIS colour term were missing from the column, {w}", "c1_pf15_prediction")
    c = [x for x, e in zip(b["c1_pf17b_colour_scale"], b["c1_pf17b_colour_scale_err"])][1:]
    o["colScale"] = (f"{100 * max(abs(x - 1) for x in c):.1f}", "largest change of the BP-RP scale with time, per cent, first short block left out", "c1_pf17b")
    o["plxMed"] = (f"{i['L1_none_plx_all_median']:.1f}", "median shift of an RR Lyrae parallax by the uncorrected colour signal, micro-arcsec", "c1_impact_pf17b")
    o["plxHi"] = (f"{i['L1_none_plx_all_p95']:.0f}", "95th percentile of the same, micro-arcsec", "c1_impact_pf17b")
    # what the uncorrected signal does to a parallax, in units of the parallax error of the same fit (median star)
    for n, z in (("Twelve", "12-13"), ("Thirteen", "13-14.5")):
        o["plxSig" + n] = (f"{i[f'L1_none_plx_over_err_{z}_median']:.1f}", f"typical (median) shift of an RR Lyrae parallax by the uncorrected colour signal, in parallax errors, G = {z}", "c1_impact_pf17b")
        o["plxLow" + n] = (f"{i[f'L07_none_plx_over_err_{z}_median']:.1f}", f"the same if the true mean level of the column were 30 per cent lower, G = {z}", "c1_impact_pf17b")
    o["plxSigFaint"] = (f"{max(i[f'L1_none_plx_over_err_{z}_median'] for z in ('16-17', '17-18', '18-19')):.1f}", "the same for G >= 16 (largest of the three bins)", "c1_impact_pf17b")
    # why the correction needs a smooth colour: typical error left in the positions without a correction, and after a correction with the colours measured on the single visits
    for n, z in (("Bright", "13-14.5"), ("Faint", "18-19")):
        o["rawNone" + n] = (f"{i[f'L1_none_rms_{z}_median']:.0f}", f"error left in the positions of an RR Lyrae with G = {z} without any colour correction, micro-arcsec (median star)", "c1_impact_pf17b")
        o["rawFix" + n] = (f"{i[f'L1_single_rms_{z}_median']:.0f}", f"the same after a correction with the column and the colours measured on the single visits, G = {z}, micro-arcsec", "c1_impact_pf17b")
    o["rawSmooth"] = (f"{mean([i[f'L1_smoothn_rms_{z}_median'] for z in ('12-13', '13-14.5', '14.5-16', '16-17')]):.0f}", "error left in the positions of an RR Lyrae with G < 17 after a correction with the column and a SMOOTH colour, its own error included, micro-arcsec (mean of the medians of four magnitude bins)", "c1_impact_pf17b")
    o["rawSmoothFaint"] = (f"{i['L1_smoothn_rms_18-19_median']:.0f}", "the same for G = 18-19", "c1_impact_pf17b")
    # one colour per star: processing flags
    o["nVisits"] = (f"{R('colour_flags')['visits_total']:,}", f"visits of the RR Lyrae and Cepheids of the two fits; processed with an epoch colour: {R('colour_flags')['epoch_colour_visits_total']}", "colour_flags")
    # share of the changes that the column gets right, and a rule of thumb for users
    for v, n, w in ((1, "Pre", "preceding field"), (2, "Fol", "following field")):
        g = lambda k: b[f"c1_pf17b_time{v}_{k}"]
        o["share" + n] = (f"{100 * explained(g('measured'), g('column')):.0f}", f"per cent of the VARIANCE of the measured changes with time that the column explains as published (1 - variance of measured minus column / variance of measured, over the blocks), {w}", "c1_pf17b")
    # what is left in ONE visit after using the column: a star crosses one CCD row per visit, so the mismatch with time and the mismatch between the rows add up (in squares)
    for v, n, w in ((1, "Pre", "preceding field"), (2, "Fol", "following field")):
        g = lambda k: b[f"c1_pf17b_row{v}_{k}"]
        o["chiRowEqual" + n] = (f"{g('chi_right'):.0f}", f"chi2 for 'measured = column' between the 7 CCD rows, {w}, {g('dof')} degrees of freedom", "c1_pf17b")
        o["chiRowFlat" + n] = (f"{g('chi_flat'):.0f}", f"chi2 for 'no difference between the 7 CCD rows', {w}, {g('dof')} degrees of freedom", "c1_pf17b")
        q = [sum((a - c) ** 2 for a, c in zip(b[f"c1_pf17b_{x}{v}_measured"], b[f"c1_pf17b_{x}{v}_column"])) / len(b[f"c1_pf17b_{x}{v}_column"]) for x in ("time", "row")]
        o["left" + n] = (f"{math.sqrt(sum(q)):.1f}", f"rule of thumb, {w}: error left in one visit after using the column = this x the star's change in nu_eff, mas um (time and CCD rows together; a lower limit, the mean level is not tested)", "c1_pf17b")
        o["leftUas" + n] = (f"{1e3 * math.sqrt(sum(q)) * p['c1_pf17_sd_dnu_median']:.0f}", f"the same as a shift for the median star's rms colour change, {w}, micro-arcsec", "c1_pf17b, c1_pf17")
    # audit of 23 December: brightness or colour? (PF18)
    q = R("c1_pf18")
    o["brightD"] = (f"{-q['c1_pf18_t1_both_all_dchi2']:.0f}", "by how much colour fits the mismatch better than brightness, chi2, same number of free values, both fields", "c1_pf18")
    for v, n, w in ((0, "Pre", "preceding field"), (1, "Fol", "following field")):
        o["brightFree" + n] = (f"{q['c1_pf18_t3_colour_with_bright_free_chi2'][v]:.0f}", f"chi2 for 'measured = column' when a brightness-linked shift is free in every time block, {w}, 19 degrees of freedom", "c1_pf18")
    f = ROOT / "results/c1_v5c.json"
    if f.exists():                                       # Version 5, the Cepheids
        c5 = R("c1_v5c")
        o["nCeph"] = (str(c5["c1_v5c_n_primary"]), "Cepheids in the fit", "c1_v5c")
        for v, n, w in ((1, "Pre", "preceding field"), (2, "Fol", "following field")):
            o["sCeph" + n] = (pm(c5[f"c1_v5c_s_map{v}"], c5[f"c1_v5c_e_map{v}"], 2), f"mismatch of the Cepheids relative to that of the RR Lyrae, {w} (1 = the same, 0 = none)", "c1_v5c")
            o["chiCephEqual" + n] = (f"{c5[f'c1_v5c_chi_right{v}']:.0f}", f"chi2 for 'measured = column', Cepheids, {w}, 18 degrees of freedom (the first block has no Cepheid data)", "c1_v5c")
            o["chiCephFlat" + n] = (f"{c5[f'c1_v5c_chi_flat{v}']:.0f}", f"chi2 for 'the factor does not change', Cepheids, {w}, 18 degrees of freedom (the first block has no Cepheid data)", "c1_v5c")
            o["shareCeph" + n] = (f"{100 * explained(c5[f'c1_v5c_measured{v}'], c5[f'c1_v5c_column{v}']):.0f}", f"per cent of the VARIANCE of the Cepheids' measured changes with time that the column explains as published (defined as for the RR Lyrae), {w}", "c1_v5c")
            o["pShape" + n] = (f"{c5[f'c1_v5c_p_shape_map{v}']:.3f}", f"p-value for 'the Cepheids' mismatch has the same pattern in time as that of the RR Lyrae': the chance of differences this large if it were exactly the same, {w}; the limit set beforehand was 0.001", "c1_v5c")
        o["cloudZ"] = (f"{max(abs(c5[f'c1_v5c_iii_clouds{v}'] / c5[f'c1_v5c_iii_clouds{v}_err']) for v in (1, 2)):.1f}", "largest difference between the two Clouds, in error bars (following field); the limit set beforehand was 3", "c1_v5c")
    f = ROOT / "results/c1_pf20.json"
    if f.exists():
        q = R("c1_pf20")
        o["brightDCeph"] = (f"{-q['c1_pf20_cepheids_both_dchi2']:.0f}", "the same comparison (colour better than brightness, chi2) for the Cepheids", "c1_pf20")
    # only used in the full version (paper/full/main.tex)
    for v, n, w in ((1, "Pre", "preceding field"), (2, "Fol", "following field")):
        g = lambda k: b[f"c1_pf17b_time{v}_{k}"]
        o["att" + n] = (f"{g('ratio'):.2f}", f"share of a simulated signal that the fit returns, time blocks, {w}; the measured curve is divided by it", "c1_pf17b")
        o["pInj" + n] = (f"{g('injection_p'):.3f}", f"p-value of the check that simulated data give the column back, time blocks, {w}; the limit set beforehand was 0.01", "c1_pf17b")
        for k, s_ in (("measured", "M"), ("column", "C")):
            o["late" + s_ + n] = (f"{sum(g(k)[16:19]) / 3:.1f}", f"{'measured change' if s_ == 'M' else 'change of the column'}, mean of the three blocks 2018.97-2019.79, {w}, mas um", "c1_pf17b")
        a = [b[f"c1_pf17b_row{v}_{k}"] for k in ("measured", "column")]
        o["rmsRow" + n] = (f"{math.sqrt(sum((x - y) ** 2 for x, y in zip(*a)) / 7):.2f}", f"rms difference measured - column between the CCD rows, {w}, mas um", "c1_pf17b")
        q = R("c1_pf22")
        o["red" + n] = (pm(q[f"c1_pf22_red_on_blue{v}"], q[f"c1_pf22_red_on_blue{v}_err"], 2), f"mismatch of the reddest third of the RR Lyrae relative to that of the bluest third, {w} (1 = the same); error as for misMid", "c1_pf22")
        o["chiStatic" + n] = (f"{R('c1_static')['blue'][f'f{v}_chi_right']:.0f}", f"chi2 for 'measured = column', constant stars measured with the default colour, {w}, 19 degrees of freedom", "c1_static")
    q = R("colour_flags")["rrl"]
    o["visitsPerCell"] = (f"{q['visits'] / q['stars'] / (2 * len(b['c1_pf17b_time1_column'])):.0f}", "visits of one RR Lyrae star per field of view and time block (mean)", "colour_flags")
    o["nStatic"] = (str(R("c1_static")["blue"]["n_stars"]), "constant stars measured with the default colour, first look", "c1_static")
    q = R("c1_pf18")
    o["brightExpC"] = (f"{-q['c1_pf18_t1_expected_if_colour']:.0f}", "the same comparison as brightD, expected if colour is the cause (colour better by this much)", "c1_pf18")
    o["brightExpB"] = (f"{q['c1_pf18_t1_expected_if_bright']:.0f}", "expected if brightness is the cause (brightness better by this much)", "c1_pf18")
    o["plxAbove"] = (f"{100 * i['L1_plx_shift_above_error_bright']:.0f}", "per cent of the RR Lyrae with G < 14.5 whose parallax is shifted by more than its error by the uncorrected signal", "c1_impact_pf17b")
    for n, z in (("Seventeen", "17-18"), ("Eighteen", "18-19")):
        o["worse" + n] = (f"{100 * (1 - i[f'L1_helps_single_{z}']):.0f}", f"per cent of the RR Lyrae with G = {z} whose positions get worse by a correction with single-visit colours", "c1_impact_pf17b")
    o["freshCorr"] = (f"{min(R('audit_fresh')[f'f{v}_corr_measured_with_pf17b'] for v in (1, 2)):.2f}", "correlation of the measured curves with those of a second, separately written program (lower of the two fields)", "audit_fresh")
    s5 = [x for x in csv.DictReader(open(ROOT / "data/derived/c1_v5_sample.csv", encoding="utf-8")) if x["primary"] in ("1", "True")]
    for c0 in ("LMC", "SMC"):
        o["nCeph" + c0] = (str(sum(x["region"] == c0 for x in s5)), f"Cepheids of the fit in the {c0}", "../data/derived/c1_v5_sample.csv")
    # review 010, round 1
    P, V, Q, B3 = R("c1_pf22"), R("c1_v5c"), R("c1_pf15"), R("c1_pf18")
    for v, n, w in ((1, "Pre", "preceding field"), (2, "Fol", "following field")):
        for k, m, z in (("mid", "Mid", "14.5-17"), ("faint", "Faint", "17-19")):
            o["mis" + m + n] = (pm(P[f"c1_pf22_{k}_on_bright{v}"], P[f"c1_pf22_{k}_on_bright{v}_err"], 2), f"size of the mismatch of the RR Lyrae with G = {z} relative to those with G < 14.5, {w}; error: larger of the fit's and the one from leaving out time blocks", "c1_pf22")
        o["cloudDiff" + n] = (pm(V[f"c1_v5c_iii_clouds{v}"], V[f"c1_v5c_iii_clouds{v}_err"], 2), f"size of the Cepheid mismatch, LMC minus SMC, {w}", "c1_v5c")
        x = [m - c for m, c in zip(b[f"c1_pf17b_time{v}_measured"], b[f"c1_pf17b_time{v}_column"])]
        o["freeUp" + n] = (f"{sum(p * q for p, q in zip(x, B3['c1_pf18_t3_curve'][v - 1])) / sum(p * p for p in x):.1f}", f"factor by which the mismatch grows when a brightness term is free in every time block and CCD row (least squares through zero), {w}", "c1_pf17b, c1_pf18")
    o["jointGain"] = (f"{B3['c1_pf18_t1_both_all_gain_joint'] - B3['c1_pf18_t1_both_all_gain_colour']:.0f}", "fall in chi2 when the free brightness terms are added to the colour terms, both fields, all RR Lyrae", "c1_pf18")
    o["jointDof"] = (str(P["c1_pf22_rank_both"] - P["c1_pf22_rank_colour"]), "free values that the brightness terms add (54 columns, 2 of them redundant)", "c1_pf22")
    o["scaleFolBright"] = (f"{P['c1_pf22_scale2_12-13']:.2f}", "best single scale factor of the column, following field, G = 12-13", "c1_pf22")
    o["scaleFolFaint"] = (f"{P['c1_pf22_scale2_17-18']:.2f}", "the same for G = 17-18", "c1_pf22")
    o["scaleFolDiff"] = (pm(P["c1_pf22_diff2_17-18_12-13"], P["c1_pf22_diff2_17-18_12-13_err"], 2), "difference of the two; error: largest of the scatter between stars and leaving out tenths or twentieths of the time span", "c1_pf22")
    o["pShapeMin"] = (f"{min(V[f'c1_v5c_p_shape_{c0}{v}'] for c0 in ('map', 'L', 'av0', 'av2') for v in (1, 2)):.3f}", "lowest p of the shape test over the four colour conversions and both fields", "c1_v5c")
    o["injRmsPre"] = (f"{b['c1_pf17b_time1_injection_rms']:.1f}", "rms deviation of the recovered from the injected curve in units of the real error bars, preceding field", "c1_pf17b")
    o["colFirst"] = (pm(b["c1_pf17b_colour_scale"][0], b["c1_pf17b_colour_scale_err"][0], 2), "scale of the BP-RP colours in the short first block (1 = unchanged)", "c1_pf17b")
    o["plxSmoothTwelve"] = (f"{i['L1_smoothn_plx_over_err_12-13_median']:.1f}", "typical parallax shift left after a correction with a smooth colour, in parallax errors, G = 12-13", "c1_impact_pf17b")
    # audit of 24 December 2026 (independent reviewer and Claude)
    V5, F = R("c1_v5_reported"), R("audit_fresh")
    o["nSelected"] = (str(sum(1 for _ in open(ROOT / "data/derived/c1_full_analysis_sample.csv", encoding="utf-8")) - 1), "RR Lyrae stars selected; those with fewer than 10 usable colours are not in the fit", "../data/derived/c1_full_analysis_sample.csv")
    for v, n, w in ((1, "Pre", "preceding field"), (2, "Fol", "following field")):
        g = lambda k: b[f"c1_pf17b_time{v}_{k}"]
        o["corr" + n] = (f"{corr(g('measured'), g('column')):.2f}", f"correlation of the measured curve and the column over the time blocks, {w}", "c1_pf17b")
        o["attRow" + n] = (f"{b[f'c1_pf17b_row{v}_ratio']:.2f}", f"share of a simulated signal that the fit returns, CCD rows, {w}; the measured row curve is divided by it", "c1_pf17b")
        o["mean" + n + "Val"] = (f"{j[f'c1_pf16_g_t{v}']:.2f}", f"mean{n} without its error", "c1_pf16")
        o["agisNew" + n] = (f"{Q[f'c1_pf15_map_new{v}_all']:.2f}", f"average scale over DR4 when Gaia's second colour term (linear part) is added to the column, {w}", "c1_pf15")
        x, y = F[f"f{v}_measured"], g("measured")
        o["freshAmp" + n] = (f"{100 * (1 - sum((a - mean(x)) * (c - mean(y)) for a, c in zip(x, y)) / sum((c - mean(y)) ** 2 for c in y)):.0f}", f"per cent by which the curve of the second program is smaller (regression on the main curve), {w}", "audit_fresh, c1_pf17b")
        o["rowCeph" + n] = (pm(V5[f"c1_v5r_row_s{v}"], V5[f"c1_v5r_row_s{v}_err"], 2), f"mismatch of the Cepheids between the CCD rows relative to that of the RR Lyrae, {w}; reported, not part of the test", "c1_v5_reported")
        o["sameMag" + n] = (pm(V5[f"c1_v5r_same_mag_s{v}"], V5[f"c1_v5r_same_mag_s{v}_err"], 2), f"as sCeph, but relative to the RR Lyrae with 14.5 <= G < 17 only, {w}; reported, not part of the test", "c1_v5_reported")
        o["gCeph" + n] = (pm(V5[f"c1_v5r_g_t{v}"], V5[f"c1_v5r_g_t{v}_err"], 2), f"best single scale factor of the column for the Cepheids, {w}, error from leaving out time blocks", "c1_v5_reported")
        q = V5[f"c1_v5r_p_shape_undivided{v}"]
        o["pUndiv" + n] = (f"{q:.3f}" if q >= 0.001 else f"{q:.4f}", f"pShape without the allowance for the scatter between sky regions, {w}", "c1_v5_reported")
        o["infl" + n] = (f"{max(1.0, V[f'c1_v5c_s_err_patch_jack{v}'] / V[f'c1_v5c_s_err_gls{v}']) ** 2:.2f}", f"number by which the chi2 of the shape test was divided (fixed in the plan), {w}", "c1_v5c")
    T, W = R("c1_fov_tests_full"), R("c1_within_visit")
    for v, n, w in ((1, "Pre", "preceding field"), (2, "Fol", "following field")):
        o["loop" + n] = (f"{T[f'c1_ft_m2_g_{v}_all'] - T[f'c1_ft_fov_g_{v}_all']:.2f}", f"change of the single scale factor of a field when the colours come from a Fourier series (order 2) in pulsation phase instead of from G, same stars and model, {w}", "c1_fov_tests_full")
        o["within" + n] = (pm(W[f"c1_wv_map{v}"], W[f"c1_wv_map{v}_err"], 2), f"scale of the part of the column that differs between the CCDs of a visit, average over the RR Lyrae, {w}", "c1_within_visit")
    o["convSmaller"] = (f"{100 * (1 - mean([Q[f'c1_pf15_L_old{v}_all'] / Q[f'c1_pf15_map_old{v}_all'] for v in (1, 2)])):.0f}", "per cent by which the average scale is smaller with the relation of Lindegren et al. (2021) in place of the model spectra", "c1_pf15")
    return o


def tex(o):
    o = {k: (rf"\ensuremath{{{v}}}" if v.startswith("-") else v, t, f) for k, (v, t, f) in o.items()}          # a real minus sign, not a hyphen
    return "% GENERATED by src/paper_numbers.py. Do not edit: change the analysis and run it again.\n" + "".join(
        rf"\newcommand{{\{k}}}{{{v}}}  % {t} [results/{f}]" + "\n" for k, (v, t, f) in o.items())


if __name__ == "__main__":
    o = build()
    J, X = ROOT / "results/paper_numbers.json", ROOT / "paper/overleaf/numbers.tex"
    js = json.dumps({k: {"value": v, "meaning": t, "source": f} for k, (v, t, f) in o.items()}, indent=1)
    if "--check" in sys.argv:
        ok = J.read_text(encoding="utf-8") == js and X.read_text(encoding="utf-8") == tex(o)
        print("PASS" if ok else "FAIL", len(o), "numbers against their sources")
        sys.exit(not ok)
    J.write_text(js, encoding="utf-8")
    X.write_text(tex(o), encoding="utf-8")
    print(tex(o))
