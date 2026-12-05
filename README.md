# In-situ polymerised gel electrolytes: a conductivity database of 40 papers and a re-check of my lab measurements

*An open, checked table of gel polymer electrolytes made by polymerising a monomer inside the liquid electrolyte, the
statistics of their room-temperature conductivity, and what it says about the gels I made in the lab in 2025.*

**Author:** Aleksandr Zinovev · **Companion project:** [anode-free-gel-model](https://github.com/zinovev-av/anode-free-gel-model) (how conductive a gel must be for a cell to work) · lab data: my own (MIPT "Scientific Mentor" programme, post-lithium-ion systems lab, May–Nov 2025) · analysis code: this repository

## The question

In 2025 I made gel polymer electrolytes (GPE) of acrylamide + PEGDA cross-linked with AIBN inside a succinonitrile/LiTFSI
melt, on PVDF, PVDF-HFP and PVDF/PMMA membranes, and measured their conductivity with blocking Al electrodes.
Two questions:

1. **What conductivity do such gels reach in the literature, and what does it depend on?**
2. **Where do my own measurements sit, and are they right?**

## Main results

![by liquid](figures/fig1_conductivity_by_liquid.png)

1. **The table.** 43 entries from 41 papers (2012–2025): 13 from my original lab table, 30 added. Every DOI was
   matched to the paper's title (Crossref, PubMed/PMC, publisher or index page) except one: the original table had the RSC
   manuscript-template placeholder `10.1039/x0xx00000x`, so that entry is excluded, which leaves 40 papers. 37 of 42 conductivity values were re-read from the abstract or full text;
   one was corrected (8 → 8.81 mS/cm, measured at 30 °C, not "RT"), one year and one first author were corrected.
2. **Typical in-situ gels conduct 0.5–5 mS/cm at 20–30 °C**, whatever the liquid: medians 1.5 mS/cm for carbonates
   (n = 9, 95 % CI 0.6–5.9), 1.7 for ethers (n = 6), 1.4 for ionic liquids (n = 3), **0.57 mS/cm for succinonitrile (n = 6,
   CI 0.23–1.3)**. With this many papers the liquids cannot be told apart (Kruskal–Wallis p = 0.26); succinonitrile gels are
   about 2.6× lower than carbonate gels (p = 0.09). Solvent-free networks are lower again (0.06–0.4 mS/cm).
   Only gels formed in situ are counted (one film swollen after curing is in the table but not in the statistics).
3. **Gels inside a porous membrane tend to be lower:** median 0.65 vs 1.5 mS/cm with and without a membrane (n = 7 vs 17,
   p = 0.06 — a hint, not a result), as expected from the extra tortuosity of the membrane. The way of curing makes no
   difference (thermal 1.3 vs UV 1.4 mS/cm, p = 1.0).
4. **Polymer content explains the loss relative to the liquid.** The two papers that report both the gel and its liquid
   (10 and ~45 wt % polymer) keep 87 % and 19 % of the liquid conductivity; the Mackie–Meares obstruction model
   ((1−φ)/(1+φ))² gives 67 % and 14 % — the right size, about 25 % low.
   For my gels (15 wt % polymer) it predicts **σ_gel ≈ 0.55 × σ_liquid ≈ 0.5–1.6 mS/cm** for a LiTFSI/succinonitrile
   liquid of 1–3 mS/cm (salt/succinonitrile electrolytes reach up to 3 mS/cm at 25 °C, Alarco et al. 2004).

   ![polymer content](figures/fig2_polymer_content.png)
5. **My lab values improved by one to two orders of magnitude over the project.**
   * July–August (gels on PVDF / PVDF-HFP / PVDF-PMMA, recomputed from the lab journal): 0.4–4.4 µS/cm, best
     19 ± 3 µS/cm on PVDF/PMMA — 30–85× below the expected band, the others 10²–10³× below.
   * September (gels with 2 M LiTFSI/SN, recomputed from the lab slides and sheets, `data/lab_autumn_2025.csv`):
     0.2–630 µS/cm, depending mostly on the membrane. Plain PVDF-HFP stays at 0.2–0.8 µS/cm; PVDF-HFP/SN reaches
     8–41 µS/cm; the free-standing gel GPE17 gives 55 ± 12 µS/cm (555 µm thick); an electrospun VDF-TFE mat 0.11 mS/cm;
     and the PVDF-HFP/SN/LiTFSI membrane **0.09–0.63 mS/cm** (GPE16, GPE21; best 0.63 ± 0.03 mS/cm).
     Drying the gels for 2.5 days at room temperature lowered PVDF-HFP/SN from 17–18 to 0.6–1 µS/cm.
   The best value lies at the literature median for succinonitrile gels (0.57 mS/cm) and inside the band expected from
   the obstruction model. So the low summer values most likely came from the early membranes and the way they were
   filled, not from the chemistry.
   * **Correction to my talk.** The talk gives 0.2–0.5 mS/cm for the gel in a polyimide separator. The lab sheets show
     these values were measured on PVDF-HFP/SN/LiTFSI membranes; the polyimide separators of GPE21 were only measured
     for thickness (37–46 µm), and the later pouch cells with them give only the whole-cell resistance (≈13 Ω).
     The conductivity of the gel in the polyimide separator is therefore not known.
   All recomputed September values agree with the slides to within 4 %, except one (GPE14 PVDF-HFP1: slide 0.37,
   recomputed 0.77 µS/cm).

6. **One value in the journal is off by a factor of 100.** For 22.07.2025 the journal gives 2.9×10⁻⁴ S/cm; its own
   R = 270 Ω and thickness 15.7 µm give 2.9×10⁻⁶ S/cm. Two values from 21.07 differ from the recomputed ones by ×0.6 and ×1.7
   (probably another thickness was used). The August values agree to 1 %.

   ![lab](figures/fig3_lab_recomputed.png)
7. **What a correct measurement should look like.** With 16 mm electrodes, a 1 mS/cm gel of 80 µm has R ≈ 4 Ω;
   the July–August cells showed 270–5800 Ω. Either those gels really were far worse,
   or the resistance was read from the wrong part of the spectrum. Without the raw spectra this cannot be decided
   (see Limits). The journal points to one likely cause: the precursor repeatedly started to gel **before** the
   membranes were soaked (24.07, 29.07), so the pores may never have been filled.

   ![R vs thickness](figures/fig4_R_vs_thickness.png)

## What to do next time (a measurement protocol)

* Save every spectrum (1 MHz → 0.1 Hz) and check it with a Kramers–Kronig test before reading a resistance.
* Take R from the high-frequency intercept (or an R–(R‖Q)–Q fit), and subtract the resistance of the empty cell measured the same way.
* Measure the liquid precursor (SN/LiTFSI, no monomer) in the same cell first: it should give 1–3 mS/cm. If it does not, the
  set-up is wrong, not the gel.
* Fix the thickness with a spacer ring instead of a micrometer on a soft gel (the journal spreads are ±15–40 %).
* Soak the membranes in fresh precursor within an hour of mixing; initiate only after the pores are filled.

## What is in the repository

| part | file |
|---|---|
| literature table (43 entries, 23 columns, with the source of each number) | `data/gpe_systems.csv` |
| my lab measurements as written in the journal (R, every thickness reading) | `data/lab_journal_zinovev.csv` |
| my September gels from the lab slides and sheets (R, thickness, σ as written) | `data/lab_autumn_2025.csv` |
| the values as reported in my conference talk, for reference | `data/lab_reported_talk.csv` |
| loading, σ = l/(RS) with uncertainties, Mackie–Meares, bootstrap | `gpedb/core.py` |
| all statistics and figures | `scripts/analyze.py` → `results/summary.json`, `results/lab_recomputed.csv` |
| checks | `tests/test_database.py` |

Columns `value_check` and `doi_check` say where each number and DOI was verified (abstract, full text, Crossref, PubMed,
publisher page). Rows S02, S05, S09, S10, S12 come from my original table and could not be re-checked; they are shown
hollow in Fig. 1 and kept out of the statistics.

## Limits

* Values are each paper's own: different cells, electrodes and temperatures (20–30 °C, no Arrhenius correction; ±30 %
  for typical activation energies). "Room temperature" is taken as 25 °C.
* The papers were found by keyword search; abstracts tend to report the best composition, so the medians describe
  *reported best* gels, not typical ones.
* Groups are small (3–10 papers); the tests can detect only large differences.
* Polymer wt % is used instead of volume fraction (polymer and liquid densities are 1.1–1.3 g/cm³).
* The expected value ignores the membrane: a porous PVDF film adds a tortuosity (MacMullin) factor, typically 3–10, so
  the real gap for the best gel may be closer to 3–30×.
* Some lab thicknesses look doubtful: on 22.07 a gel on PVDF reads 16 µm (one reading 7 µm), on 21.07 53 µm on the same
  membrane type; only the August entries say the Al foil was subtracted. The temperature of the lab measurements was not recorded.
* The lab spectra were saved on the lab computer and are not in this repository; only the resistances written in the journal,
  the slides and the sheets are used (mean thickness and its spread as written; individual readings exist only for GPE17 and GPE21). The cause of the low values is therefore a hypothesis, not a result.

## Reproduce

```bash
pip install -r requirements.txt
python scripts/analyze.py
pytest -q
```

## References

Mackie & Meares, Proc. R. Soc. A 232, 498 (1955) · Alarco et al., Nat. Mater. 3, 476 (2004), doi:10.1038/nmat1158 ·
the 40 papers of the table: see `data/gpe_systems.csv` (DOI column).

## How to cite

Zinovev A. *In-situ polymerised gel electrolytes: a conductivity database and a re-check of lab measurements* (2026).
https://github.com/zinovev-av/gpe-insitu-database
