"""Isotope-dilution estimate of hydrothermal zircon (hz) replacing metamict zircon (mz).

m_hz = C_SiO2 * m_SiO2 * (X29_SiO2 - R_hz * X28_SiO2)
       / (C_mz * (R_hz * X28_mz - X29_mz))

Uncertainties are estimated by Monte Carlo: d29Si_hz, w_29SiO2 and KG_H2O are
drawn from independent normal distributions (mean, sd) taken from the input
file, and the equation is evaluated for every draw.

Rates in the main output are averaged over each experiment's full duration.
Interval ("instantaneous") rates are also written to
<output stem>_interval_rates.csv: hz per kg H2O in each experiment minus that
in the experiment of the next shortest duration (zero at t = 0), divided by
the difference in duration.

Usage:
    python isotope_dilution.py QS_input.csv
    python isotope_dilution.py HZ_input.csv -n 200000 --seed 1 -o HZ_results.csv

Input CSV columns (header names must match):
    Expt, duration (d),
    d29Si_hz (permil), d29Si_hz (permil)_sd,
    w_29SiO2 (g),      w_29SiO2 (g)_sd,
    KG_H2O,            KG_H2O_sd
"""
import argparse
import csv
from pathlib import Path

import numpy as np

# --- constants -------------------------------------------------------------
N_A = 6.02214076e23          # Avogadro's number (1/mol)
C_SIO2 = 1                   # atomic conc. of Si in SiO2 = 1 Si atom per molecule of SiO2
C_MZ = 1                     # atomic conc. of Si in ZrSiO4 = 1 atom per molecule
X29_SIO2 = 0.99              # 29Si atomic fraction in spike SiO2
X28_SIO2 = 1 - X29_SIO2      # 28Si atomic fraction in spike SiO2
# Natural Si abundance in metamict zircon (ASSUMPTION - edit if measured)
X28_MZ = 0.92223
X29_MZ = 0.04685
R_STD = 0.05074              # NBS28 29Si/28Si
GFW_29SIO2 = 61.0            # g/mol
GFW_ZIRCON = 183.31          # g/mol ZrSiO4 (91.224 + 28.086 + 4*15.999)

# --- input column names ----------------------------------------------------
COL_ID = "Expt"
COL_DAYS = "duration (d)"
COL_DELTA = "d29Si_hz (permil)"
COL_W = "w_29SiO2 (g)"
COL_KG = "KG_H2O"
SD = "_sd"


def r_hz(delta29):
    """29Si/28Si of hydrothermal zircon from delta notation."""
    return (delta29 / 1000 + 1) * R_STD


def molecules_sio2(w_g):
    return w_g / GFW_29SIO2 * N_A


def molecules_hz(m_sio2, r):
    num = C_SIO2 * m_sio2 * (X29_SIO2 - r * X28_SIO2)
    den = C_MZ * (r * X28_MZ - X29_MZ)
    return num / den


def compute(days, delta, w_si, kg_h2o):
    """Return (R_hz, m_SiO2, m_hz, rate, w_hz). Works on scalars or arrays."""
    r = r_hz(delta)
    m_sio2 = molecules_sio2(w_si)
    m_hz = molecules_hz(m_sio2, r)
    mol_hz = m_hz / N_A
    seconds = days * 86400
    rate = mol_hz / kg_h2o / seconds              # mol hz / kg H2O / s
    w_hz = rate * kg_h2o * seconds * GFW_ZIRCON   # g (rate * kg H2O * t * GFW)
    return r, m_sio2, m_hz, rate, w_hz


def read_input(path):
    """Read experiments from a CSV file; skips blank rows, tolerates a BOM."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        reader.fieldnames = [h.strip() for h in reader.fieldnames]
        rows = []
        for row in reader:
            if not row.get(COL_ID, "").strip():
                continue
            rows.append({
                "id": row[COL_ID].strip(),
                "days": float(row[COL_DAYS]),
                "delta": float(row[COL_DELTA]),
                "delta_sd": float(row[COL_DELTA + SD]),
                "w": float(row[COL_W]),
                "w_sd": float(row[COL_W + SD]),
                "kg": float(row[COL_KG]),
                "kg_sd": float(row[COL_KG + SD]),
            })
    return rows


R_MZ = X29_MZ / X28_MZ          # 29Si/28Si of metamict zircon
R_SPIKE = X29_SIO2 / X28_SIO2    # 29Si/28Si of spike SiO2


def monte_carlo(e, n, rng):
    """Draw n normal samples of the uncertain inputs and propagate them.

    Draws with R_hz outside (R_mz, R_spike), or with non-positive w_29SiO2 or
    KG_H2O, are physically impossible (m_hz <= 0 or a near-zero denominator
    that blows up) and are discarded. Returns (rate, w_hz, n_rejected,
    conc_draws) where conc_draws is mol hz / kg H2O for all n draws, with
    rejected draws set to NaN (used for the interval rates).
    """
    delta = rng.normal(e["delta"], e["delta_sd"], n)
    w_si = rng.normal(e["w"], e["w_sd"], n)
    kg = rng.normal(e["kg"], e["kg_sd"], n)
    r, _, m_hz, rate, w_hz = compute(e["days"], delta, w_si, kg)
    ok = (r > R_MZ) & (r < R_SPIKE) & (w_si > 0) & (kg > 0)
    conc = np.where(ok, m_hz / N_A / kg, np.nan)
    return rate[ok], w_hz[ok], int(n - ok.sum()), conc


def interval_rates(experiments, conc_mc):
    """Instantaneous (interval) rates between successive experiment durations.

    Experiments are sorted by duration and the hydrothermal-zircon amount,
    normalized per kg H2O of each experiment (mol hz / kg H2O), is
    differenced against the experiment of the next shortest duration; the
    first interval starts from zero hz at t = 0:

        rate(t_i-1 -> t_i) = (n_hz,i/kg_i - n_hz,i-1/kg_i-1) / (t_i - t_i-1)

    Monte Carlo draws of the two experiments are independent, so draws are
    paired element-wise; pairs where either draw was rejected are dropped.
    A negative rate means the shorter experiment yielded more hz than the
    longer one.
    """
    order = sorted(range(len(experiments)), key=lambda i: experiments[i]["days"])
    rows = []
    prev_id, prev_days, prev_conc, prev_mc = "start", 0.0, 0.0, None
    for i in order:
        e = experiments[i]
        conc = molecules_hz(molecules_sio2(e["w"]), r_hz(e["delta"])) / N_A / e["kg"]
        dt_s = (e["days"] - prev_days) * 86400
        rate = (conc - prev_conc) / dt_s
        mc = conc_mc[i] if prev_mc is None else conc_mc[i] - prev_mc
        mc = mc[np.isfinite(mc)] / dt_s
        rows.append([f"{prev_id}-{e['id']}", prev_days, e["days"],
                     prev_conc, conc, rate, *summarize(mc)])
        prev_id, prev_days, prev_conc, prev_mc = e["id"], e["days"], conc, conc_mc[i]
    return rows


def summarize(x):
    """mean, sd, median, 2.5th and 97.5th percentiles."""
    p2_5, med, p97_5 = np.percentile(x, [2.5, 50, 97.5])
    return np.mean(x), np.std(x, ddof=1), med, p2_5, p97_5


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="input CSV file")
    ap.add_argument("-o", "--output",
                    help="output CSV (default: <input stem>_results.csv)")
    ap.add_argument("-n", "--n-draws", type=int, default=100_000,
                    help="Monte Carlo draws per experiment (default 100000)")
    ap.add_argument("--seed", type=int, default=None,
                    help="random seed for reproducible results")
    args = ap.parse_args()

    in_path = Path(args.input)
    out_path = Path(args.output) if args.output else \
        in_path.with_name(f"{in_path.stem}_results.csv")
    rng = np.random.default_rng(args.seed)
    experiments = read_input(in_path)

    header = ["Experiment", "Duration_d",
              "delta29Si_hz_permil", "delta29Si_hz_permil_sd",
              "w_29SiO2_g", "w_29SiO2_g_sd", "KG_H2O", "KG_H2O_sd",
              "R_hz", "m_SiO2_molecules", "m_hz_molecules",
              "rate_mol_hz_per_kgH2O_per_s",
              "rate_MC_mean", "rate_MC_sd", "rate_MC_median",
              "rate_MC_p2.5", "rate_MC_p97.5",
              "w_hz_g",
              "w_hz_MC_mean_g", "w_hz_MC_sd_g", "w_hz_MC_median_g",
              "w_hz_MC_p2.5_g", "w_hz_MC_p97.5_g", "w_hz_MC_rel_sd_pct",
              "MC_draws", "MC_rejected"]
    rows = []

    print(f"Input: {in_path}   Monte Carlo draws: {args.n_draws}")
    print(f"{'Exp':>8} {'t(d)':>5} {'R_hz':>8} {'w_hz (g)':>11} "
          f"{'MC mean':>11} {'MC sd':>10} {'2.5%':>11} {'97.5%':>11} {'rel sd':>7} {'rejected':>8}")
    conc_mc = []
    for e in experiments:
        r, m_sio2, m_hz, rate, w_hz = compute(e["days"], e["delta"], e["w"], e["kg"])
        rate_mc, w_mc, n_rej, conc = monte_carlo(e, args.n_draws, rng)
        conc_mc.append(conc)
        rs = summarize(rate_mc)
        ws = summarize(w_mc)
        rel = 100 * ws[1] / ws[0]
        rows.append([e["id"], e["days"],
                     e["delta"], e["delta_sd"], e["w"], e["w_sd"],
                     e["kg"], e["kg_sd"],
                     r, m_sio2, m_hz, rate, *rs, w_hz, *ws, rel,
                     args.n_draws, n_rej])
        print(f"{e['id']:>8} {e['days']:>5g} {r:>8.4f} {w_hz:>11.3e} "
              f"{ws[0]:>11.3e} {ws[1]:>10.2e} {ws[3]:>11.3e} {ws[4]:>11.3e} "
              f"{rel:>6.2f}% {n_rej:>8}")

    with open(out_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)
    print(f"Results written to {out_path}")

    # --- interval (instantaneous) rates between successive durations --------
    int_path = out_path.with_name(f"{out_path.stem}_interval_rates.csv")
    int_rows = interval_rates(experiments, conc_mc)
    int_header = ["Interval", "t_start_d", "t_end_d",
                  "hz_start_mol_per_kgH2O", "hz_end_mol_per_kgH2O",
                  "rate_mol_hz_per_kgH2O_per_s",
                  "rate_MC_mean", "rate_MC_sd", "rate_MC_median",
                  "rate_MC_p2.5", "rate_MC_p97.5"]
    print("\nInterval rates (mol hz / kg H2O / s), relative to next shortest experiment")
    print(f"{'Interval':>16} {'days':>7} {'rate':>11} {'MC mean':>11} "
          f"{'MC sd':>10} {'2.5%':>11} {'97.5%':>11}")
    for row in int_rows:
        print(f"{row[0]:>16} {row[1]:>3g}-{row[2]:<3g} {row[5]:>11.3e} "
              f"{row[6]:>11.3e} {row[7]:>10.2e} {row[9]:>11.3e} {row[10]:>11.3e}")
    with open(int_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(int_header)
        writer.writerows(int_rows)
    print(f"Interval rates written to {int_path}")


if __name__ == "__main__":
    main()
