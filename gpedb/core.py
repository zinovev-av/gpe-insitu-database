"""Loading, cleaning and basic statistics for the GPE database and the lab journal data.

Everything is in plain numpy/pandas/scipy so that it can be read in one sitting.
Units: conductivity in S/cm, thickness in micrometres, resistance in ohm.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

# Blocking-electrode cell used in the lab: Al discs, 16 mm diameter (lab journal, 21.07.2025).
ELECTRODE_DIAMETER_CM = 1.6
ELECTRODE_DIAMETER_ERR_CM = 0.01  # assumed: +-0.1 mm on a punched disc

DOI_RE = re.compile(r"^10\.\d{4,9}/\S+$")
PLACEHOLDER_DOIS = {"10.1039/x0xx00000x"}  # RSC manuscript template, not a real DOI


def load_systems(path: Path | str = DATA / "gpe_systems.csv") -> pd.DataFrame:
    """Load the literature table and add helper columns.

    usable       : DOI looks valid and is not a template placeholder
    checked      : the conductivity value was re-read from the abstract or full text
    rt           : measured at 20-30 C (temperature-matched subset)
    log_sigma    : log10 of conductivity in S/cm
    """
    df = pd.read_csv(path, dtype={"id": str})
    df["sigma_S_cm"] = df["sigma_S_cm"].astype(float)
    df["doi_ok"] = df["doi"].apply(lambda d: bool(DOI_RE.match(str(d))) and d not in PLACEHOLDER_DOIS)
    df["usable"] = df["doi_ok"] & (df["doi_check"] != "invalid") & (df["origin"] != "reference")
    df["checked"] = df["value_check"].isin(["abstract", "full text"])
    df["rt"] = df["T_C"].between(20, 30)
    df["log_sigma"] = np.log10(df["sigma_S_cm"])
    # rows N29/N30 are extra compositions from the same paper as N13; keep them out of
    # between-paper statistics so one paper is not counted three times
    df["independent"] = ~df["id"].isin(["N29", "N30"])
    return df


def sigma_from_R(R_ohm, thickness_um, diameter_cm=ELECTRODE_DIAMETER_CM):
    """Conductivity sigma = l / (R * S) for a disc of the given diameter, in S/cm."""
    area = np.pi * (np.asarray(diameter_cm) / 2.0) ** 2
    return np.asarray(thickness_um) * 1e-4 / (np.asarray(R_ohm) * area)


def load_lab(path: Path | str = DATA / "lab_journal_zinovev.csv") -> pd.DataFrame:
    df = pd.read_csv(path)
    df["readings"] = df["thickness_um_readings"].apply(lambda s: np.array([float(v) for v in str(s).split(";")]))
    return df


def lab_table(df: pd.DataFrame | None = None) -> pd.DataFrame:
    """Recompute conductivity from the journal's own R and thickness readings.

    Uncertainty: thickness = mean +- standard deviation of the readings (the spread is real:
    the gels are uneven), R as written, electrode diameter +-0.1 mm. Errors added in quadrature
    in relative terms. The journal value is kept next to the recomputed one.
    """
    if df is None:
        df = load_lab()
    out = []
    for _, r in df.iterrows():
        x = r["readings"]
        l, sl = x.mean(), x.std(ddof=1)
        R = float(r["R_ohm"])
        sR = float(r["R_err_ohm"]) if pd.notna(r["R_err_ohm"]) else np.nan
        sig = float(sigma_from_R(R, l))
        rel = np.sqrt((sl / l) ** 2 + (0 if np.isnan(sR) else (sR / R) ** 2)
                      + (2 * ELECTRODE_DIAMETER_ERR_CM / ELECTRODE_DIAMETER_CM) ** 2)
        journal = float(r["sigma_written_in_journal_S_cm"])
        out.append(dict(date=r["date"], sample=r["sample"], membrane=r["membrane"], R_ohm=R,
                        R_err_ohm=sR, thickness_um=l, thickness_sd_um=sl, n_readings=len(x),
                        sigma_S_cm=sig, sigma_err_S_cm=sig * rel, sigma_journal_S_cm=journal,
                        journal_over_recomputed=journal / sig))
    return pd.DataFrame(out)


def mackie_meares(phi):
    """Mackie-Meares obstruction model: sigma_gel / sigma_liquid = ((1 - phi) / (1 + phi))**2.

    phi is the polymer volume fraction. Mackie & Meares, Proc. R. Soc. A 232, 498 (1955).
    """
    phi = np.asarray(phi, dtype=float)
    return ((1 - phi) / (1 + phi)) ** 2


def bootstrap_median_ci(values, n_boot=10000, alpha=0.05, seed=0):
    """Median and percentile bootstrap confidence interval (in the units of `values`)."""
    v = np.asarray(values, dtype=float)
    rng = np.random.default_rng(seed)
    meds = np.median(rng.choice(v, size=(n_boot, v.size), replace=True), axis=1)
    return float(np.median(v)), float(np.quantile(meds, alpha / 2)), float(np.quantile(meds, 1 - alpha / 2))

def autumn_table(path: Path | str = DATA / "lab_autumn_2025.csv") -> pd.DataFrame:
    """September 2025 lab gels from the lab slides and sheets, with sigma recomputed from R and mean thickness."""
    df = pd.read_csv(path)
    df["sigma_S_cm"] = sigma_from_R(df["R_ohm"], df["thickness_um"])
    rel = np.sqrt((df["thickness_sd_um"] / df["thickness_um"]) ** 2 + (df["R_err_ohm"].fillna(0) / df["R_ohm"]) ** 2
                  + (2 * ELECTRODE_DIAMETER_ERR_CM / ELECTRODE_DIAMETER_CM) ** 2)
    df["sigma_err_S_cm"] = df["sigma_S_cm"] * rel
    df["reported_over_recomputed"] = df["sigma_reported_S_cm"] / df["sigma_S_cm"]
    return df
