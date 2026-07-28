#!/usr/bin/env python
"""
Read-length distributions parameterised by PUBLISHED (mean, read-N50) pairs.

Why this file exists
--------------------
resolvability.PLATFORMS specifies each platform by (median, sigma) of a lognormal.
Those two numbers are not what sequencing papers report, and the inherited values
imply distributions that do not match real libraries: ont_ul as (median 55 kb,
sigma 1.15) has MEAN length 55*exp(1.15^2/2) = 106 kb, i.e. it claims the average
ultra-long read is 106 kb. Real UL libraries report mean read length in the tens of
kb with N50 around 100 kb. Because P(span) for a 200 kb element lives entirely in the
upper tail of the read-length distribution, getting that tail wrong changes the
headline conclusion, so the distributions are re-derived here from the two summaries
that ARE reported.

Parameterisation
----------------
For a lognormal with median m and shape s:
    mean = m * exp(s^2 / 2)
    N50  = m * exp(s^2)          (the length-weighted median, which is what read-N50
                                  means: half the bases sit in reads longer than it)
Inverting:
    s = sqrt(2 * ln(N50 / mean))
    m = mean^2 / N50
so a platform is fully specified by its reported (mean, N50), and N50 > mean is
required (always true for real libraries).

Values used (typical of current published libraries; each is a round figure chosen to
sit inside the commonly reported range rather than at an optimistic extreme):
    hifi_revio       mean 18 kb,  N50 20 kb    PacBio Revio HiFi, 15-20 kb size select
    ont_r1041_std    mean 12 kb,  N50 28 kb    ONT R10.4.1 standard ligation library
    ont_ul           mean 30 kb,  N50 100 kb   ONT ultra-long (Circulomics/NEB UL)
    ont_ul_best      mean 45 kb,  N50 180 kb   best-case UL, for sensitivity only
    ont_duplex       mean 14 kb,  N50 20 kb    ONT duplex
    illumina_2x150   fixed 150 bp
Accuracies are per-base modal accuracies for current chemistries.

Because these are literature-typical rather than measured from a specific run, the
sensitivity of every conclusion to them is reported explicitly (see sensitivity.py):
the parameters are an input assumption of the model, not a measurement of this study.
"""
import numpy as np
from resolvability import ReadLengthModel

# name: (mean_bp, n50_bp, per-base accuracy)
SPECS = {
    "hifi_revio":     (18_000.0,  20_000.0, 0.9990),
    "ont_r1041_std":  (12_000.0,  28_000.0, 0.9950),
    "ont_ul":         (30_000.0, 100_000.0, 0.9930),
    "ont_ul_best":    (45_000.0, 180_000.0, 0.9930),
    "ont_duplex":     (14_000.0,  20_000.0, 0.9995),
    "illumina_2x150": (150.0,        150.0, 0.9990),
}


def lognormal_from_mean_n50(mean, n50):
    """(median, sigma) of the lognormal with the given mean and read-N50."""
    if n50 <= mean:
        raise ValueError(f"read-N50 ({n50}) must exceed mean ({mean})")
    s = np.sqrt(2.0 * np.log(n50 / mean))
    m = mean ** 2 / n50
    return float(m), float(s)


def platform_model_calibrated(name):
    mean, n50, acc = SPECS[name]
    if name == "illumina_2x150":
        mdl = ReadLengthModel("fixed", dict(length=150.0))
    else:
        med, sig = lognormal_from_mean_n50(mean, n50)
        mdl = ReadLengthModel("lognorm_kb", dict(median_kb=med / 1000.0, sigma=sig))
    mdl.name = name
    mdl.accuracy = acc
    mdl.spec_mean = mean
    mdl.spec_n50 = n50
    return mdl


def summarise():
    rows = []
    for k in SPECS:
        m = platform_model_calibrated(k)
        if m.kind == "fixed":
            rows.append(dict(platform=k, spec_mean=m.spec_mean, spec_n50=m.spec_n50,
                             fitted_mean=150.0, fitted_n50=150.0, median=150.0,
                             sigma=0.0, accuracy=m.accuracy,
                             frac_gt_100kb=0.0, frac_gt_250kb=0.0))
            continue
        rv = m._rv
        med, sig = m.params["median_kb"] * 1000, m.sigma
        rows.append(dict(platform=k, spec_mean=m.spec_mean, spec_n50=m.spec_n50,
                         fitted_mean=float(rv.mean()),
                         fitted_n50=float(med * np.exp(sig ** 2)),
                         median=med, sigma=sig, accuracy=m.accuracy,
                         frac_gt_100kb=float(rv.sf(100_000)),
                         frac_gt_250kb=float(rv.sf(250_000))))
    return rows


if __name__ == "__main__":
    import pandas as pd
    df = pd.DataFrame(summarise())
    print(df.to_string(index=False))
