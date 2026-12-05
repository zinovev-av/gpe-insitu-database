"""All numbers and figures of the database project.

python scripts/analyze.py  ->  figures/*.png, results/summary.json, results/lab_recomputed.csv
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from gpedb import (load_systems, lab_table, sigma_from_R, mackie_meares, autumn_table,  # noqa: E402
                   bootstrap_median_ci)

FIG = ROOT / "figures"
RES = ROOT / "results"
FIG.mkdir(exist_ok=True)
RES.mkdir(exist_ok=True)

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 150, "savefig.bbox": "tight"})
CLASS_ORDER = ["carbonate", "ether", "ionic liquid", "succinonitrile", "solvent-free", "unknown"]
COLORS = {"carbonate": "#3b6ea5", "ether": "#5aa469", "ionic liquid": "#a066b0",
          "succinonitrile": "#d9822b", "solvent-free": "#8c8c8c", "unknown": "#c0c0c0"}
LAB_COLOR = "#c0392b"


def main():
    df = load_systems()
    lab = lab_table()
    lab.to_csv(RES / "lab_recomputed.csv", index=False)
    summary: dict = {}

    # ------------------------------------------------------------------ 1. what is in the table
    lit = df[df["usable"]]
    summary["n_rows_total"] = int(len(df))
    summary["n_literature_rows"] = int((df["origin"] != "reference").sum())
    summary["n_usable"] = int(len(lit))
    summary["n_independent_papers_usable"] = int(lit["independent"].sum())
    summary["n_value_checked"] = int((lit["checked"]).sum())
    summary["excluded"] = df.loc[~df["usable"] & (df["origin"] != "reference"), ["id", "doi", "note"]].to_dict("records")
    summary["not_checked_ids"] = lit.loc[~lit["checked"], "id"].tolist()

    # main analysis set: usable, value re-checked, 20-30 C, independent papers
    # in-situ only: films polymerised first and swollen afterwards (in_situ == "no") are left out
    main = lit[lit["checked"] & lit["rt"] & lit["independent"] & (lit["in_situ"] != "no")].copy()
    summary["n_main_set"] = int(len(main))

    # ------------------------------------------------------------------ 2. by liquid phase
    groups = {}
    for c in CLASS_ORDER:
        v = main.loc[main["solvent_class"] == c, "log_sigma"].values
        if len(v) == 0:
            continue
        med, lo, hi = bootstrap_median_ci(v) if len(v) >= 3 else (float(np.median(v)), np.nan, np.nan)
        groups[c] = dict(n=int(len(v)), median_S_cm=10 ** med,
                         ci95_S_cm=[10 ** lo, 10 ** hi] if len(v) >= 3 else None,
                         min_S_cm=10 ** v.min(), max_S_cm=10 ** v.max())
    summary["by_liquid_phase"] = groups
    test_classes = [c for c in ["carbonate", "ether", "ionic liquid", "succinonitrile", "solvent-free"]
                    if (main["solvent_class"] == c).sum() >= 3]
    kw = stats.kruskal(*[main.loc[main["solvent_class"] == c, "log_sigma"].values for c in test_classes])
    summary["kruskal_wallis_liquid_phase"] = dict(classes=test_classes, H=float(kw.statistic), p=float(kw.pvalue))
    gel_liquid = main[main["solvent_class"].isin(["carbonate", "ether", "ionic liquid", "succinonitrile"])]
    solvfree = main[main["solvent_class"] == "solvent-free"]
    mw = stats.mannwhitneyu(gel_liquid["log_sigma"], solvfree["log_sigma"], alternative="greater")
    summary["gels_vs_solvent_free"] = dict(n_gel=int(len(gel_liquid)), n_free=int(len(solvfree)),
                                           U=float(mw.statistic), p_one_sided=float(mw.pvalue))
    sn_vs_carb = stats.mannwhitneyu(main.loc[main.solvent_class == "carbonate", "log_sigma"],
                                    main.loc[main.solvent_class == "succinonitrile", "log_sigma"],
                                    alternative="two-sided")
    summary["carbonate_vs_succinonitrile"] = dict(U=float(sn_vs_carb.statistic), p=float(sn_vs_carb.pvalue))

    # support membrane / initiation
    # a porous support membrane (not a linear polymer host or a filler)
    MEMBRANE = "PVDF-HFP|nanofibre|nonwoven|polyimide|separator|cellulose|electrospun"
    main["has_support"] = main["support"].fillna("").str.contains(MEMBRANE, case=False)
    sup = main[main["solvent_class"].isin(["carbonate", "ether", "ionic liquid", "succinonitrile"])]
    a, b = sup.loc[sup.has_support, "log_sigma"], sup.loc[~sup.has_support, "log_sigma"]
    summary["support_effect"] = dict(n_with=int(len(a)), n_without=int(len(b)),
                                     median_with_S_cm=10 ** float(np.median(a)), median_without_S_cm=10 ** float(np.median(b)),
                                     p_two_sided=float(stats.mannwhitneyu(a, b).pvalue))
    th = sup[sup["initiation"].str.contains("thermal")]["log_sigma"]
    uv = sup[sup["initiation"].str.contains("UV")]["log_sigma"]
    summary["initiation_effect"] = dict(n_thermal=int(len(th)), n_uv=int(len(uv)),
                                        median_thermal_S_cm=10 ** float(np.median(th)), median_uv_S_cm=10 ** float(np.median(uv)),
                                        p_two_sided=float(stats.mannwhitneyu(th, uv).pvalue))

    # ------------------------------------------------------------------ 3. polymer content
    pairs = df[df["sigma_liquid_S_cm"].notna() & df["polymer_wt_pct"].notna()]
    mm = []
    for _, r in pairs.iterrows():
        phi = r["polymer_wt_pct"] / 100.0  # wt% used as a proxy for volume fraction (densities 1.1-1.3 g/cm3)
        mm.append(dict(id=r["id"], first_author=r["first_author"], polymer_wt_pct=r["polymer_wt_pct"],
                       ratio_measured=r["sigma_S_cm"] / r["sigma_liquid_S_cm"], ratio_mackie_meares=float(mackie_meares(phi))))
    summary["gel_to_liquid_ratio"] = mm

    # ------------------------------------------------------------------ 4. lab data in context
    sn_lit = main[main["solvent_class"] == "succinonitrile"]
    sn_med = 10 ** float(np.median(sn_lit["log_sigma"]))
    phi_lab = 0.15  # (AM + PEGDA) / precursor mass = 0.150 on 21.07 and 07.08 (journal masses)
    ref_liquid = df.loc[df["id"] == "R01", "sigma_S_cm"].iloc[0]  # salt/SN plastic crystal, up to 3 mS/cm (Alarco 2004)
    liq_range = np.array([1e-3, ref_liquid])  # 1-3 mS/cm for LiTFSI/SN at room temperature
    expected = liq_range * float(mackie_meares(phi_lab))
    best_lab = lab["sigma_S_cm"].max()
    summary["lab"] = dict(
        recomputed=lab[["date", "sample", "sigma_S_cm", "sigma_err_S_cm", "sigma_journal_S_cm",
                        "journal_over_recomputed"]].to_dict("records"),
        best_recomputed_S_cm=float(best_lab),
        succinonitrile_literature_median_S_cm=sn_med,
        n_succinonitrile_literature=int(len(sn_lit)),
        polymer_fraction=phi_lab,
        expected_from_mackie_meares_S_cm=expected.tolist(),
        gap_best_lab_to_SN_median=float(sn_med / best_lab),
        gap_best_lab_to_expected=[float(expected[0] / best_lab), float(expected[1] / best_lab)],
        R_expected_ohm_for_1mS_cm=dict(
            thickness_um=[15.7, 79, 167],
            R=[float(l * 1e-4 / (1e-3 * np.pi * 0.8 ** 2)) for l in [15.7, 79, 167]]),
    )

    # ------------------------------------------------------------------ figures
    talk = pd.read_csv(ROOT / "data" / "lab_reported_talk.csv")
    summary["lab"]["reported_in_talk"] = talk[["sample", "electrolyte", "sigma_low_S_cm", "sigma_high_S_cm"]].to_dict("records")
    aut = autumn_table()
    meas = aut.dropna(subset=["R_ohm"])
    summary["lab"]["autumn_2025"] = dict(
        rows=meas[["experiment", "sample", "membrane", "sigma_S_cm", "sigma_err_S_cm", "sigma_reported_S_cm",
                   "reported_over_recomputed"]].to_dict("records"),
        best_S_cm=float(meas["sigma_S_cm"].max()),
        best_sample=str(meas.loc[meas["sigma_S_cm"].idxmax(), "experiment"] + " " + meas.loc[meas["sigma_S_cm"].idxmax(), "sample"]),
        polyimide_separator_measured=bool(aut.loc[aut["membrane"].str.contains("polyimide"), "R_ohm"].notna().any()),
        gap_best_autumn_to_SN_median=float(sn_med / meas["sigma_S_cm"].max()),
    )
    fig1(main, lit, lab, sn_med, expected, meas)
    fig2(mm, phi_lab, expected, liq_range)
    fig3(lab)
    fig4(lab, expected)

    (RES / "summary.json").write_text(json.dumps(summary, indent=2, default=float))
    print(json.dumps(summary, indent=1, default=float)[:3000])


def fig1(main, lit, lab, sn_med, expected, aut):
    fig, ax = plt.subplots(figsize=(7.8, 3.6))
    rng = np.random.default_rng(1)
    classes = [c for c in CLASS_ORDER if (main["solvent_class"] == c).any()]
    for i, c in enumerate(classes):
        v = main.loc[main["solvent_class"] == c, "sigma_S_cm"].values
        x = i + rng.uniform(-0.15, 0.15, len(v))
        ax.scatter(x, v, s=22, color=COLORS[c], edgecolor="k", linewidth=0.3, zorder=3)
        ax.hlines(np.median(v), i - 0.28, i + 0.28, color="k", lw=1.2, zorder=4)
        ax.text(i, 2.2e-2, f"n={len(v)}", ha="center", fontsize=7)
    # rows not in the main set (value not re-checked, or T outside 20-30 C), shown hollow
    other = lit[~lit.index.isin(main.index) & lit["solvent_class"].isin(classes) & lit["independent"]]
    for _, r in other.iterrows():
        i = classes.index(r["solvent_class"])
        ax.scatter(i + 0.32, r["sigma_S_cm"], s=18, facecolor="none", edgecolor=COLORS[r["solvent_class"]], zorder=3)
    i_lab = len(classes)
    ax.errorbar(i_lab + np.linspace(-0.2, 0.2, len(lab)), lab["sigma_S_cm"], yerr=lab["sigma_err_S_cm"],
                fmt="D", ms=5, color=LAB_COLOR, mec="k", mew=0.4, capsize=2, zorder=5)
    i_aut = i_lab + 1
    mk = {"none": "s", "PVDF-HFP/SN/LiTFSI": "D", "PVDF-HFP/SN 4": "o", "PVDF-HFP cast": "v", "VDF-TFE": "^"}
    for k, r in aut.reset_index().iterrows():
        m = next(v for key, v in mk.items() if r["membrane"].startswith(key) or key in r["membrane"])
        ax.errorbar(i_aut + (k / max(len(aut) - 1, 1) - 0.5) * 0.5, r.sigma_S_cm, yerr=r.sigma_err_S_cm, fmt=m, ms=4.5,
                    color=LAB_COLOR, mec="k", mew=0.4, capsize=1.5, zorder=5)
    ax.axhspan(*expected, color=COLORS["succinonitrile"], alpha=0.15, lw=0)
    ax.text(i_lab - 0.2, expected[1] * 1.15, "expected for this gel\n(obstruction model)", fontsize=6.5,
            color="#8a4b0f", va="bottom")
    ax.set_xticks(range(len(classes) + 2), [c.replace(" ", "\n").replace("succinonitrile", "succino-\nnitrile").replace("solvent-free", "solvent-\nfree") for c in classes] + ["lab gels\n(journal,\nJul–Aug)", "lab gels\n(slides,\nSep)"])
    ax.set_yscale("log")
    ax.set_ylim(1e-7, 3e-2)
    ax.set_ylabel("ionic conductivity, S cm$^{-1}$ (20–30 °C)")
    ax.set_title("In-situ polymerised gel electrolytes: conductivity by liquid phase", fontsize=9)
    fig.savefig(FIG / "fig1_conductivity_by_liquid.png")
    plt.close(fig)


def fig2(mm, phi_lab, expected, liq_range):
    fig, ax = plt.subplots(figsize=(3.6, 3.0))
    phi = np.linspace(0, 0.6, 200)
    ax.plot(phi * 100, mackie_meares(phi), color="k", lw=1.2, label="Mackie–Meares")
    for p in mm:
        ax.scatter(p["polymer_wt_pct"], p["ratio_measured"], s=30, color=COLORS["carbonate"], edgecolor="k",
                   lw=0.4, zorder=3)
        ax.annotate(p["first_author"], (p["polymer_wt_pct"], p["ratio_measured"]), xytext=(4, 4),
                    textcoords="offset points", fontsize=7)
    ax.axvline(phi_lab * 100, color=LAB_COLOR, ls="--", lw=1)
    ax.text(phi_lab * 100 + 1, 0.30, "lab gel\n15 wt%", color=LAB_COLOR, fontsize=7, va="top")
    ax.set_xlabel("polymer content, wt%")
    ax.set_ylabel(r"$\sigma_\mathrm{gel}/\sigma_\mathrm{liquid}$")
    ax.set_ylim(0, 1.02)
    ax.legend(frameon=False, fontsize=7, loc="lower left")
    fig.savefig(FIG / "fig2_polymer_content.png")
    plt.close(fig)


def fig3(lab):
    fig, ax = plt.subplots(figsize=(4.6, 2.8))
    y = np.arange(len(lab))[::-1]
    ax.errorbar(lab["sigma_S_cm"], y, xerr=lab["sigma_err_S_cm"], fmt="D", color=LAB_COLOR, mec="k",
                mew=0.4, capsize=2, label="recomputed from R and thickness")
    ax.scatter(lab["sigma_journal_S_cm"], y, marker="x", color="k", s=30, zorder=4, label="written in journal")
    ax.set_yticks(y, [f"{d[5:]}  {s}" for d, s in zip(lab["date"], lab["sample"])])
    ax.set_xscale("log")
    ax.set_xlabel("conductivity, S cm$^{-1}$")
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    ax.set_xlim(1e-7, 1e-3)
    fig.savefig(FIG / "fig3_lab_recomputed.png")
    plt.close(fig)


def fig4(lab, expected):
    """Where the measured (R, l) points sit relative to lines of constant conductivity."""
    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    l = np.logspace(0.7, 2.6, 50)
    for s, ls in [(1e-6, ":"), (1e-5, "-."), (1e-4, "--"), (1e-3, "-")]:
        ax.plot(l, l * 1e-4 / (s * np.pi * 0.8 ** 2), color="k", ls=ls, lw=0.9)
        ax.text(l[-1] * 1.05, l[-1] * 1e-4 / (s * np.pi * 0.8 ** 2), f"{s:.0e}".replace("e-0", "e-"), fontsize=7, va="center")
    ax.errorbar(lab["thickness_um"], lab["R_ohm"], xerr=lab["thickness_sd_um"], fmt="D", color=LAB_COLOR,
                mec="k", mew=0.4, capsize=2)
    ax.axhspan(1, 10, color="#999", alpha=0.15, lw=0)
    ax.text(5.2, 6.0, "few-ohm region: literature-level gels land here", fontsize=6.5, color="#555")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("gel thickness, µm")
    ax.set_ylabel("resistance R, Ω (16 mm discs)")
    ax.set_title("lines: constant σ, S cm$^{-1}$", fontsize=8)
    fig.savefig(FIG / "fig4_R_vs_thickness.png")
    plt.close(fig)


if __name__ == "__main__":
    main()
