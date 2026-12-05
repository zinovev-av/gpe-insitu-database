import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gpedb import load_systems, lab_table, sigma_from_R, mackie_meares, bootstrap_median_ci  # noqa: E402


def test_table_integrity():
    df = load_systems()
    assert df["id"].is_unique
    assert (df["sigma_S_cm"] > 0).all()
    assert df["sigma_S_cm"].between(1e-8, 1).all(), "conductivity must be in S/cm"
    # the only malformed DOI is the template placeholder copied into the original table
    bad = df.loc[~df["doi_ok"], "id"].tolist()
    assert bad == ["S06"]
    assert not df.loc[df["id"] == "S06", "usable"].item()


def test_sigma_formula_matches_journal_where_journal_is_right():
    lab = lab_table()
    aug = lab[lab["date"] == "2025-08-08"]
    assert np.allclose(aug["journal_over_recomputed"], 1.0, atol=0.01)


def test_journal_slip_on_22_july():
    lab = lab_table()
    r = lab[lab["date"] == "2025-07-22"].iloc[0]
    assert 95 < r["journal_over_recomputed"] < 105  # written 2.9e-4, data give 2.9e-6


def test_sigma_units():
    # 100 um, 1 ohm, 1 cm2 -> 0.01 S/cm
    d = 2 * np.sqrt(1 / np.pi)
    assert np.isclose(sigma_from_R(1.0, 100.0, d), 0.01)


def test_mackie_meares_limits():
    assert mackie_meares(0.0) == 1.0
    phi = np.linspace(0, 0.9, 50)
    assert np.all(np.diff(mackie_meares(phi)) < 0)


def test_bootstrap_median():
    med, lo, hi = bootstrap_median_ci([1, 2, 3, 4, 5])
    assert med == 3 and lo <= med <= hi


def test_autumn_sheets_recompute():
    from gpedb import autumn_table
    d = autumn_table().dropna(subset=["R_ohm"])
    ok = d[d["sample"] != "PVDF-HFP1"]
    assert np.allclose(ok["reported_over_recomputed"], 1.0, atol=0.04)
    # GPE21 P-H-S-L-2: 67.4 um, 5.342 ohm -> 6.3e-4 S/cm (sheet value)
    r = d[(d["experiment"] == "GPE21") & (d["sample"] == "P-H-S-L-2")].iloc[0]
    assert np.isclose(r["sigma_S_cm"], 6.277e-4, rtol=1e-3)
    # the polyimide separator in GPE21 has a thickness but no resistance
    assert autumn_table().query("membrane == 'polyimide separator'")["R_ohm"].isna().all()
