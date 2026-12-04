"""
Cumulative alpha dose for zircon from present-day U and Th concentrations and age.

    D = 8*N238*(exp(l238*t) - 1) + 7*N235*(exp(l235*t) - 1) + 6*N232*(exp(l232*t) - 1)

(Murakami et al., 1991, Am. Mineral. 76:1510; Nasdala et al., 2001, Contrib. Mineral.
Petrol. 141:125), where N is the present-day number of atoms of each parent isotope per
gram of zircon, t is age in years, and 8, 7, 6 are the alpha decays per chain.

Decay constants: Jaffey et al. (1971) for 238U and 235U; Le Roux & Glendenin (1963) /
Steiger & Jaeger (1977) for 232Th. 238U/235U = 137.818 (Hiess et al., 2012).

Usage:
    python alpha_dose.py [input.csv] [output.csv]
Input columns: Sample, Age_Ma, U_ppm, Th_ppm
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

N_A = 6.02214076e23  # atoms/mol

# Decay constants (1/yr)
L238 = 1.55125e-10
L235 = 9.8485e-10
L232 = 4.9475e-11

# Isotopic abundances and atomic masses (g/mol)
U238_U235 = 137.818
F238 = U238_U235 / (U238_U235 + 1.0)  # ignores trace 234U
F235 = 1.0 / (U238_U235 + 1.0)
M238 = 238.050788
M235 = 235.043930
M232 = 232.038056


def alpha_dose(age_ma, u_ppm, th_ppm):
    """Return cumulative alpha dose in alpha events per gram."""
    t = np.asarray(age_ma, dtype=float) * 1e6
    u = np.asarray(u_ppm, dtype=float) * 1e-6   # g U per g zircon
    th = np.asarray(th_ppm, dtype=float) * 1e-6  # g Th per g zircon

    n238 = u * F238 / M238 * N_A
    n235 = u * F235 / M235 * N_A
    n232 = th / M232 * N_A

    return (8 * n238 * np.expm1(L238 * t)
            + 7 * n235 * np.expm1(L235 * t)
            + 6 * n232 * np.expm1(L232 * t))


def main():
    here = Path(__file__).resolve().parent
    infile = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "Input_Alpha_Dose_Calc.csv"
    outfile = (Path(sys.argv[2]) if len(sys.argv) > 2
               else infile.with_name(infile.stem + "_results.csv"))

    df = pd.read_csv(infile).dropna(how="all")
    dose = alpha_dose(df["Age_Ma"], df["U_ppm"], df["Th_ppm"])

    df["Th_U"] = df["Th_ppm"] / df["U_ppm"]
    df["Dose_alpha_per_g"] = dose
    df["Dose_1e18_alpha_per_g"] = dose / 1e18
    df["Dose_1e15_alpha_per_mg"] = dose / 1e18  # identical numeric value

    df.to_csv(outfile, index=False, float_format="%.6g")

    with pd.option_context("display.float_format", "{:.4g}".format, "display.width", 120):
        print(df[["Sample", "Age_Ma", "U_ppm", "Th_ppm", "Th_U", "Dose_1e18_alpha_per_g"]]
              .to_string(index=False))
    print(f"\nWrote {outfile}")


if __name__ == "__main__":
    main()
