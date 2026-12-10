"""
pfads_mof_modeling.py
=====================
PFAS-MOF adsorption modeling suite (Deliverable 3, CINVESTAV Monterrey / E. Sosa).

Fits and reports:
  1. Kinetics:       pseudo-first-order (PFO), pseudo-second-order (PSO),
                     intraparticle diffusion (Weber-Morris).
  2. Isotherms:      Langmuir, Freundlich, Sips (nonlinear, preferred) +
                     classic linearized forms for comparison.
  3. Thermodynamics: van't Hoff (delta-H, delta-S) and delta-G at each T.
  4. Interference:   percent change in qe vs. control (heat-map ready CSV).

Run:      python pfads_mof_modeling.py            (runs demo synthetic data)
          python pfads_mof_modeling.py --kinetics kinetics.csv --isotherm isotherm.csv
Install:  pip install numpy scipy pandas matplotlib
Input CSV formats (headers required, SI units):
  kinetics.csv    t_min, Ct_mg_L
  isotherm.csv    T_K, C0_mg_L, Ce_mg_L
  interference.csv interferent, level, qe_mg_g   (control rows: interferent = "control")
Outputs: PNG plots in ./figures, model_summary.csv, interference_summary.csv
NOTE: edit the constants V_L, M_G below to match your batch (10 mL, 5 mg).
"""

import argparse
import os
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------
# Experimental constants (EDIT to match your batch protocol, D3 section 2)
V_L = 0.010          # solution volume, L (10 mL)
M_G = 0.005          # MOF mass, g (5 mg)
TEMPERATURES_K = (288.15, 298.15, 308.15)
R_GAS = 8.314        # J/mol/K

OUTDIR = "figures"
os.makedirs(OUTDIR, exist_ok=True)


# ----------------------------------------------------------------------
# Model definitions
# ----------------------------------------------------------------------
def pfo(t, qe, k1):
    """Pseudo-first-order: qt = qe*(1-exp(-k1*t))"""
    return qe * (1.0 - np.exp(-k1 * t))


def pso(t, qe, k2):
    """Pseudo-second-order: qt = k2*qe^2*t / (1 + k2*qe*t)"""
    return (k2 * qe**2 * t) / (1.0 + k2 * qe * t)


def weber_morris(t, kid, C):
    """Intraparticle diffusion: qt = kid * t^0.5 + C"""
    return kid * np.sqrt(t) + C


def langmuir(Ce, qmax, KL):
    """qe = qmax*KL*Ce / (1 + KL*Ce)"""
    return (qmax * KL * Ce) / (1.0 + KL * Ce)


def freundlich(Ce, KF, n):
    """qe = KF * Ce^(1/n)"""
    return KF * Ce ** (1.0 / n)


def sips(Ce, qs, KS, a):
    """Sips: qe = qs * (KS*Ce)^a / (1 + (KS*Ce)^a)"""
    x = (KS * Ce) ** a
    return qs * x / (1.0 + x)


# ----------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------
def r2(y, yhat):
    ss_res = np.sum((y - yhat) ** 2)
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan


def aic(n, k, ss_res):
    return n * np.log(ss_res / n) + 2 * (k + 1)


def fit_model(model, x, y, p0, bounds=(-np.inf, np.inf)):
    """Nonlinear fit with graceful failure. Returns (params, yhat, R2, AIC)."""
    try:
        popt, _ = curve_fit(model, x, y, p0=p0, bounds=bounds, maxfev=20000)
        yhat = model(x, *popt)
        ss_res = float(np.sum((y - yhat) ** 2))
        return popt, yhat, r2(y, yhat), aic(len(y), len(popt), ss_res)
    except RuntimeError:
        return None, None, np.nan, np.nan


def qt_from_concentration(Ct, C0):
    """q_t (mg/g) from remaining concentration Ct (mg/L)."""
    return (C0 - np.asarray(Ct)) * V_L / M_G


# ----------------------------------------------------------------------
# Kinetics analysis
# ----------------------------------------------------------------------
def analyze_kinetics(df, label="kinetics", C0=None):
    """df columns: t_min, Ct_mg_L. C0 = initial concentration (mg/L)."""
    t = df["t_min"].to_numpy(float)
    Ct = df["Ct_mg_L"].to_numpy(float)
    if C0 is None:
        C0 = float(np.max(Ct))
    qt = qt_from_concentration(Ct, C0)

    results = {}
    fits = {}

    for name, model, p0, bounds in [
        ("PFO", pfo, (max(qt.max(), 1e-3), 0.05), ((1e-6, 1e-6), (np.inf, np.inf))),
        ("PSO", pso, (max(qt.max(), 1e-3), 0.01), ((1e-6, 1e-8), (np.inf, np.inf))),
        ("Weber-Morris", weber_morris, (1.0, 0.0), ((0.0, -np.inf), (np.inf, np.inf))),
    ]:
        popt, yhat, rr, aa = fit_model(model, t, qt, p0, bounds)
        results[name] = {"params": popt, "R2": rr, "AIC": aa}

    print(f"\n=== Kinetics [{label}] (C0 = {C0:.3f} mg/L, qe_max = {qt.max():.2f} mg/g) ===")
    summary_rows = []
    if results["PFO"]["params"] is not None:
        qe, k1 = results["PFO"]["params"]
        print(f"  PFO : qe = {qe:8.3f} mg/g   k1 = {k1:8.4f} 1/min   R2 = {results['PFO']['R2']:.4f}")
    if results["PSO"]["params"] is not None:
        qe, k2 = results["PSO"]["params"]
        print(f"  PSO : qe = {qe:8.3f} mg/g   k2 = {k2:8.5f} g/mg/min   R2 = {results['PSO']['R2']:.4f}")
    if results["Weber-Morris"]["params"] is not None:
        kid, C = results["Weber-Morris"]["params"]
        print(f"  WM  : kid = {kid:8.4f} mg/g/min^0.5   C = {C:8.3f}   R2 = {results['Weber-Morris']['R2']:.4f}")
        print("        (multi-linearity in the WM plot => film vs intraparticle stages)")

    for name, res in results.items():
        params = res["params"] if res["params"] is not None else []
        row = {"dataset": label, "analysis": "kinetics", "model": name}
        for i, v in enumerate(params):
            row[f"p{i+1}"] = v
        row.update({"R2": res["R2"], "AIC": res["AIC"]})
        summary_rows.append(row)

    # Plot: fits
    plt.figure(figsize=(6, 4))
    plt.plot(t, qt, "ko", ms=5, label="experimental")
    tt = np.linspace(t.min(), t.max(), 300)
    for name, model, color in [("PFO", pfo, "tab:blue"), ("PSO", pso, "tab:red"),
                               ("Weber-Morris", weber_morris, "tab:green")]:
        if results[name]["params"] is not None:
            plt.plot(tt, model(tt, *results[name]["params"]), color=color, label=name)
    plt.xlabel("t (min)")
    plt.ylabel("q_t (mg/g)")
    plt.title(f"Kinetics — {label}")
    plt.legend()
    plt.tight_layout()
    plt.savefig(f"{OUTDIR}/kinetics_{label}.png", dpi=200)
    plt.close()

    # Weber-Morris diagnostic plot
    plt.figure(figsize=(6, 4))
    plt.plot(np.sqrt(t), qt, "ko", ms=5)
    plt.xlabel("t^0.5 (min^0.5)")
    plt.ylabel("q_t (mg/g)")
    plt.title(f"Weber-Morris — {label}")
    plt.tight_layout()
    plt.savefig(f"{OUTDIR}/weber_morris_{label}.png", dpi=200)
    plt.close()

    return summary_rows


# ----------------------------------------------------------------------
# Isotherm analysis (per temperature) + thermodynamics from same data
# ----------------------------------------------------------------------
def analyze_isotherms(df, label="isotherm"):
    """df columns: T_K, C0_mg_L, Ce_mg_L."""
    summary_rows = []
    plt.figure(figsize=(6, 4))
    kd_by_T = []

    for T in sorted(df["T_K"].unique()):
        sub = df[df["T_K"] == T]
        Ce = sub["Ce_mg_L"].to_numpy(float)
        qe = (sub["C0_mg_L"].to_numpy(float) - Ce) * V_L / M_G

        print(f"\n=== Isotherm [{label}] T = {T:.2f} K ===")
        fits = {
            "Langmuir": fit_model(langmuir, Ce, qe, (max(qe.max(), 1e-3), 1.0),
                                  ((1e-6, 1e-6), (np.inf, np.inf))),
            "Freundlich": fit_model(freundlich, Ce, qe, (1.0, 2.0),
                                    ((1e-6, 0.1), (np.inf, 10.0))),
            "Sips": fit_model(sips, Ce, qe, (max(qe.max(), 1e-3), 1.0, 1.0),
                              ((1e-6, 1e-6, 0.2), (np.inf, np.inf, 3.0))),
        }
        for name, (popt, yhat, rr, aa) in fits.items():
            if popt is None:
                print(f"  {name:10s}: fit failed (extend C range or relax bounds)")
                continue
            if name == "Langmuir":
                pretty = f"qmax={popt[0]:.2f} mg/g, KL={popt[1]:.4f} L/mg"
            elif name == "Freundlich":
                pretty = f"KF={popt[0]:.3f}, 1/n={1.0/popt[1]:.3f}"
            else:  # Sips
                pretty = f"qs={popt[0]:.2f}, KS={popt[1]:.4f}, a={popt[2]:.3f}"
            print(f"  {name:10s}: {pretty}   R2 = {rr:.4f}")
            row = {"dataset": f"{label}_T{T:.0f}", "analysis": "isotherm", "model": name}
            for i, v in enumerate(popt):
                row[f"p{i+1}"] = v
            row.update({"R2": rr, "AIC": aa})
            summary_rows.append(row)

        # Langmuir separation factor RL (favorability check) at highest C0
        if fits["Langmuir"][0] is not None:
            KL = fits["Langmuir"][0][1]
            C0max = float(sub["C0_mg_L"].max())
            RL = 1.0 / (1.0 + KL * C0max)
            print(f"  Langmuir RL at C0max: {RL:.4f}  (0 < RL < 1 => favorable)")

        kd_by_T.append({"T_K": T, "Kd_L_g": float(np.mean(qe / Ce))})

        cc = np.linspace(max(Ce.min(), 1e-6), Ce.max(), 300)
        if fits["Langmuir"][0] is not None:
            plt.plot(cc, langmuir(cc, *fits["Langmuir"][0]), "-", label=f"Langmuir {T:.0f}K")
        if fits["Freundlich"][0] is not None:
            plt.plot(cc, freundlich(cc, *fits["Freundlich"][0]), "--", label=f"Freundlich {T:.0f}K")
        plt.plot(Ce, qe, "o", ms=5)

    plt.xlabel("Ce (mg/L)")
    plt.ylabel("qe (mg/g)")
    plt.title(f"Isotherms — {label}")
    plt.legend()
    plt.tight_layout()
    plt.savefig(f"{OUTDIR}/isotherm_{label}.png", dpi=200)
    plt.close()

    # Thermodynamics from Kd = qe/Ce per temperature (use the linear region of the
    # isotherm in real data: filter to low Ce before calling if needed)
    if len(kd_by_T) >= 2:
        th = pd.DataFrame(kd_by_T)
        x = 1.0 / th["T_K"].to_numpy(float)
        y = np.log(th["Kd_L_g"].to_numpy(float))
        slope, intercept = np.polyfit(x, y, 1)
        dH = -slope * R_GAS / 1000.0            # kJ/mol
        dS = intercept * R_GAS                  # J/mol/K

        print(f"\n=== Thermodynamics [{label}] (Kd = qe/Ce) ===")
        print(f"  Kd (L/g) per T: {', '.join(f'{r.T_K:.0f}K={r.Kd_L_g:.3f}' for r in th.itertuples())}")
        print(f"  delta-H = {dH:8.2f} kJ/mol   delta-S = {dS:8.2f} J/mol/K")
        for T in th["T_K"]:
            dG = -R_GAS * T * np.interp(1.0 / T, x, y) / 1000.0
            print(f"  delta-G at {T:.1f} K = {dG:8.2f} kJ/mol")
        if abs(dH) > 40:
            print("  |delta-H| > 40 kJ/mol => chemisorption regime (coordination expected).")

        plt.figure(figsize=(5, 4))
        plt.plot(x * 1000, y, "ko")
        plt.plot(x * 1000, slope * x + intercept, "r-")
        plt.xlabel("1/T (x10^-3 K^-1)")
        plt.ylabel("ln Kd")
        plt.title(f"van't Hoff — {label}")
        plt.tight_layout()
        plt.savefig(f"{OUTDIR}/vant_hoff_{label}.png", dpi=200)
        plt.close()

        summary_rows.append({"dataset": label, "analysis": "thermo", "model": "vantHoff",
                             "p1": dH, "p2": dS,
                             "R2": r2(y, slope * x + intercept), "AIC": np.nan})

    return summary_rows


# ----------------------------------------------------------------------
# Interference table: percent change of qe (or any response) vs control
# ----------------------------------------------------------------------
def analyze_interference(df, control_label="control", ref_col="qe_mg_g", group_col="interferent"):
    """df columns: interferent, level, qe_mg_g (control rows: interferent == 'control')."""
    base = df[df[group_col] == control_label][ref_col].mean()
    out = []
    for (name, lvl), sub in df.groupby([group_col, "level"]):
        if name == control_label:
            continue
        change = 100.0 * (sub[ref_col].mean() - base) / base
        out.append({"interferent": name, "level": lvl, "mean_qe": sub[ref_col].mean(),
                    "pct_change_vs_control": change,
                    "within_15pct": bool(abs(change) <= 15.0)})
    res = pd.DataFrame(out)
    print("\n=== Interference (acceptance: |change| <= 15%) ===")
    print(res.to_string(index=False))
    res.to_csv("interference_summary.csv", index=False)
    return res


# ----------------------------------------------------------------------
# Demo data (synthetic) so the script runs out of the box.
# Replace with pd.read_csv(...) of your real sheets.
# ----------------------------------------------------------------------
def demo_data():
    rng = np.random.default_rng(42)
    C0 = 10.0
    t = np.array([0, 5, 15, 30, 60, 120, 240.0])
    qe_true, k2_true = 45.0, 0.004          # mg/g, g/mg/min
    qt = (k2_true * qe_true**2 * t) / (1 + k2_true * qe_true * t)
    qt = qt + rng.normal(0, 1.0, qt.size)
    kin = pd.DataFrame({"t_min": t, "Ct_mg_L": C0 - qt * M_G / V_L})

    Ce = np.array([0.05, 0.1, 0.5, 1, 5, 10, 25, 50])
    qmax, KL = 60.0, 0.8
    rows = []
    for T in TEMPERATURES_K:
        KL_T = KL * np.exp(-800.0 * (1.0 / T - 1.0 / 298.15))   # mild T dependence
        # Mass-balance consistency: C0 = Ce + q*M/V so that
        # qe = (C0 - Ce)*V/M recovers q at every point.
        for ce in Ce + rng.normal(0, 0.01 * Ce.max(), Ce.size):
            ce = max(ce, 1e-4)
            q = (qmax * KL_T * ce) / (1 + KL_T * ce)
            rows.append({"T_K": T, "C0_mg_L": ce + q * M_G / V_L, "Ce_mg_L": ce})
    iso = pd.DataFrame(rows)
    return kin, iso


# ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="PFAS-MOF adsorption modeling")
    ap.add_argument("--kinetics", help="CSV: t_min, Ct_mg_L")
    ap.add_argument("--isotherm", help="CSV: T_K, C0_mg_L, Ce_mg_L")
    ap.add_argument("--interference", help="CSV: interferent, level, qe_mg_g")
    ap.add_argument("--c0", type=float, default=None, help="C0 mg/L for kinetics")
    args = ap.parse_args()

    all_rows = []

    if args.kinetics:
        kin = pd.read_csv(args.kinetics)
        all_rows += analyze_kinetics(kin, label=os.path.basename(args.kinetics), C0=args.c0)
    if args.isotherm:
        iso = pd.read_csv(args.isotherm)
        all_rows += analyze_isotherms(iso, label=os.path.basename(args.isotherm))

    if not (args.kinetics or args.isotherm):
        kin, iso = demo_data()
        all_rows += analyze_kinetics(kin, label="demo", C0=10.0)
        all_rows += analyze_isotherms(iso, label="demo")

    if args.interference:
        analyze_interference(pd.read_csv(args.interference))

    if all_rows:
        pd.DataFrame(all_rows).to_csv("model_summary.csv", index=False)
        print("\nSaved: model_summary.csv and figures/ — attach these to Deliverable 3.")


if __name__ == "__main__":
    main()