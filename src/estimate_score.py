#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Offline geometric-mean total score estimator across the three VQCC benchmark circuits.

Computes the benchmark-normalized geometric mean across inverse sqrt (invsqrt),
DQI decoding (dqi), and DFT/HCSOS chemistry simulation (dfthcsos).

Usage:
  python src/estimate_score.py <invsqrt_cost> <dqi_cost> <dfthcsos_cost> [baseline_gm]
"""
import sys

REF = {"invsqrt": 2076774.233715282, "dqi": 24439463583672.93, "dfthcsos": 3355599588.3155365}


def gm(costs):
    ratios = [REF[k] / c for k, c in zip(("invsqrt", "dqi", "dfthcsos"), costs)]
    return ratios, (ratios[0] * ratios[1] * ratios[2]) ** (1.0 / 3.0)


def main(argv):
    if len(argv) < 4:
        print(__doc__)
        return 2
    costs = [float(a.replace(",", "")) for a in argv[1:4]]
    ratios, g = gm(costs)
    print("Ref GM  invsqrt %.6f / dqi %.6f / dfthcsos %.6f" % tuple(ratios))
    print("TotalGM %.6f" % g)
    if len(argv) > 4:
        base = float(argv[4].replace(",", ""))
        print("Delta   %.6f => %+.4f%%" % (base, (g / base - 1) * 100))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
