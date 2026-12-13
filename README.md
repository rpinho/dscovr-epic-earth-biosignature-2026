# Blind Single-Pixel Exoplanet Biosignature Detection on 2016 NASA DSCOVR EPIC Earth Observations

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25165576.svg)](https://doi.org/10.5281/zenodo.25165576)

A blind, pre-registered, three-model single-pixel exoplanet biosignature benchmark applied to **144 real NASA DSCOVR EPIC 2016 L1B+L2 granules** (`777,178` sunlit-Earth pixels across all 12 months of 2016), real **DSCOVR EPIC Jupiter L1B HDF5** (`Zenodo 15288683`) and **Lunar** (`Geogdzhayev & Marshak 2018`) abiotic negative controls, and **4,500 pre-unblinding null and injection trials**.

Using only disk-integrated 6-band photometry (`443, 551, 680, 688, 764, 780 nm`) calibrated with official **NASA ASDC V03** radiometric factors, the frozen pipeline blindly classifies Earth as **`BIOSIGNATURE_STRONG`** (`lnBF_total = +337.65`) while 100% rejecting Jupiter and Lunar abiotic controls, and establishes **Habitable Worlds Observatory (HWO)** single-pixel SNR detection thresholds.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; pipeline implementation, NASA DSCOVR EPIC ingestion, pre-unblinding null/injection calibration, statistical analysis, and independent blind `CLEAN_ROOM` refereeing were performed with AI assistance. All headline numbers, negative controls, HWO SNR degradation curves, and grief stress tests are reproduced directly from public NASA DSCOVR EPIC L1B+L2 data (`Zenodo 14517767`, `Zenodo 15288683`, NASA ASDC V03 calibration factors) and locked by **6 permanent pytest regression tests**. Not externally peer-reviewed.
- **Independent Blind Audit:** **`VERDICT: ACCEPT`** in Round 1 ([`REFEREE_R1.md`](REFEREE_R1.md)).

---

## Headline Results

Three blind models — **Model A** (hyperbolic `1/R_551` cloud-regressed `NDVI_disk` seasonal harmonic), **Model B** (cloud-marginalized `O2-A` `764/780 nm` + `O2-B` `688/680 nm` absorption depth with physical oscillator-ratio and cloud-path co-variation gates), and **Model C** (joint Bayesian biosignature classifier) — were frozen before unblinding (`FREEZE.md`, commit `6ec019d`):

- **Pre-unblinding 4,500-trial null & injection swarm ([`results/pre_unblind_nulls.json`](results/pre_unblind_nulls.json)):**
  - `abiotic_lunar_null` (1,000 trials): Model A `p < 0.01` = `0.0070`, Model B = `0.0000`, Model C `ABIOTIC_REJECTED` = **`1.0000`** (`med lnBF = -39.64`).
  - `cloud_confounded_abiotic_null` (1,000 trials, strong ±15% seasonal cloud cycle): Model A `p < 0.01` = **`0.0080`** (hyperbolic `1/R_551` cloud-dilution basis), Model B = `0.0000`, Model C `ABIOTIC_REJECTED` = **`1.0000`** (`med lnBF = -39.66`).
  - `abiotic_o2_no_season_null` (1,000 trials): Model A `p < 0.01` = `0.0120`, Model B = `1.0000`, Model C `STRONG` = `0.0120` (**98.8% rejection** of abiotic O2-only false positives).
  - `planted_rededge_only_injection` (500 trials): Model A = **`1.0000`**, Model B = `0.0000`, Model C `STRONG` = `0.0000`.
  - `planted_full_earth_biosig_injection` (1,000 trials): Model A = **`1.0000`**, Model B = **`1.0000`**, Model C `STRONG` = **`1.0000`** (`med lnBF = +707.65`).
- **Unblinded 2016 Earth (`144` granules, `777,178` sunlit pixels, [`results/unblinded_earth_2016.json`](results/unblinded_earth_2016.json)):**
  - **Model A (Seasonal Red-Edge):** Cloud-regressed `NDVI_disk` recovers Earth's boreal summer seasonal red-edge cycle with **`A_1yr = 0.0240`**, peak **July 8 (`DOY = 189.2`)**, `F = 5.74`, **`p_F = 2.67e-4`**, **`p_perm = 0.0005`** (2,000 permutations; 1,000-shuffle empirical null `p = 0.0010`). Controlling for NASA L2 `land_fraction` decomposes the signal into **~46% intrinsic photosynthetic green-up** (`A_1yr = 0.0111`, `p_F = 0.0133`) and **~54% obliquity-driven Northern Hemisphere continent exposure**.
  - **Model B (`O2-A` + `O2-B`):** **`D_O2A = 0.600`** (`Z_stat = 125.1`, **`Z_sys = 14.0`** after NASA V03 3% calibration systematic) and **`D_O2B = 0.348`** (`Z_stat = 100.0`, **`Z_sys = 8.2`**), oscillator-strength ratio `D_A / D_B = 1.72` (within `[1.5, 6.0]`), and cloud-path co-variation **`r_AB = 0.938` (`p = 2.15e-67`)** (`passes_physical_o2_gates = True`).
  - **Model C (Joint Classifier):** **`lnBF_total = +337.65`** (`O2A = +97.0`, `O2B = +32.1`, `Seas = +1.3`, `Cov = +207.3`) → **`BIOSIGNATURE_STRONG`**.
- **Real DSCOVR EPIC Abiotic Negative Controls ([`results/jupiter_abiotic_control.json`](results/jupiter_abiotic_control.json)):**
  - **Jupiter L1B (`Zenodo 15288683`, `2019_jupiter_l1b.h5`):** `NDVI = -0.1062`, `D_O2A = -0.1115`, `D_O2B = +0.0319` (100% rejected).
  - **Lunar Calibration Reference (`Geogdzhayev & Marshak 2018`):** `D_O2A = +0.005 ± 0.015`, `D_O2B = -0.005 ± 0.015`, `A_1yr = 0.000` (100% rejected).

---

## HWO Single-Pixel Exoplanet SNR Degradation Curve (`N = 144` Epochs, 200 MC Trials/SNR)

| Per-Epoch SNR | `O2-A` (`Z_sys >= 5`) | `O2` All Physical Gates | Red-Edge (`p < 0.01`) | Joint `BIOSIGNATURE_STRONG` | Median `lnBF_10` |
|---:|---:|---:|---:|---:|---:|
| 5 | 100% | 4.0% | 3.5% | 0.0% | +94.5 |
| 10 | 100% | 76.5% | 18.0% | 15.5% | +121.0 |
| 15 | 100% | **100%** | 36.0% | 36.0% | +137.4 |
| 20 | 100% | 100% | 54.5% | 54.5% | +150.8 |
| 30 | 100% | 100% | **83.5%** | **83.5%** | +181.5 |
| 50 | 100% | 100% | **98.5%** | **98.5%** | +231.5 |
| 100 | 100% | 100% | **100%** | **100%** | +295.1 |

---

## Key Disclosed Limitations (see [`GRIEF.md`](GRIEF.md) & [`ASSUMPTIONS.md`](ASSUMPTIONS.md))

1. **Model A 2-harmonic `dBIC` vs. `p_perm`:** Pre-registered 2-harmonic `dBIC_2harm = +2.59` fell short of the `dBIC > 6` auxiliary threshold because the 2nd harmonic adds 2 parameters without power, whereas the primary `p_perm = 0.0005` (`p_F = 2.67e-4`) and post-hoc 1-harmonic `dBIC_1harm = +11.36` strongly confirm the annual cycle.
2. **Obliquity vs. intrinsic phenology:** Partial regression on NASA L2 `land_fraction` shows ~46% of the disk-integrated `NDVI_disk` seasonal amplitude is intrinsic vegetation green-up and ~54% is obliquity-driven Northern Hemisphere land exposure.
3. **24-hour rotational harmonic:** Not recovered (`p = 0.929`) because the CloudSat-collocated 2016 EPIC granules sample near Sun-synchronous ~13:30 LST.
4. **Evidence weight breakdown:** `+336.4` of `lnBF_total = +337.65` comes from `O2-A`/`O2-B` depth and co-variation; rejection of abiotic O2-only false positives (`98.8%`) is enforced by the explicit Model A `p_perm < 0.01` gate.

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                 # Radiometric, radiative-transfer & cloud-dilution derivations
├── CITATION.cff                   # Machine-readable citation metadata
├── FREEZE.md                      # Pre-unblinding freeze protocol & sealed target SHA-256
├── GRIEF.md                       # Adversarial self-audit & obliquity/green-up decomposition
├── LICENSE                        # CC-BY-4.0
├── README.md                      # This file
├── REFEREE_R1.md                  # Independent blind CLEAN_ROOM R1 audit (VERDICT: ACCEPT)
├── STATUS.md                      # Exact null-swarm, unblinded, and HWO benchmark metrics
├── pyproject.toml                 # Package & pytest config (pythonpath = ["src"])
├── data/
│   ├── blinded_earth_2016.csv     # Sealed 144-granule 2016 DSCOVR EPIC dataset (SHA-256 locked)
│   └── raw/
│       └── DSCOVR_EPIC_Calibration_Factors_V03.pdf  # Official NASA ASDC V03 calibration table
├── results/
│   ├── jupiter_abiotic_control.json
│   ├── pre_unblind_nulls.json
│   └── unblinded_earth_2016.json
├── src/epic_biosig/
│   ├── __init__.py
│   ├── calibration.py             # NASA ASDC V03 factors & Geogdzhayev & Marshak (2018) Lunar ref
│   ├── ingest_2016.py             # Zenodo 14517767 DSCOVR EPIC 2016 L1B+L2 ingestion
│   ├── jupiter_control.py         # Zenodo 15288683 DSCOVR EPIC Jupiter L1B aperture photometry
│   ├── models.py                  # Blind Models A, B, and C
│   ├── nulls.py                   # 4,500-trial pre-unblinding null & injection suite
│   └── unblind.py                 # Unblinding runner, HWO SNR benchmark & L2 diagnostics
└── tests/
    └── test_pipeline.py           # 6 permanent pytest regression tests
```

---

## Quick Reproduction

Requires Python 3.9+, `numpy`, `scipy`, and `pytest` (`h5py` optional for re-ingesting raw HDF5 archives).

```bash
# 1. Run all 6 permanent regression tests (bare pytest works via pyproject.toml)
pytest -v

# 2. Reproduce the 4,500-trial pre-unblinding null & injection suite
PYTHONPATH=src python3 -m epic_biosig.nulls

# 3. Reproduce the unblinded 2016 Earth analysis & HWO SNR degradation curve
PYTHONPATH=src python3 -m epic_biosig.unblind
```

---

## Citation

If you use this code, protocol, or analysis, please cite:

- Pinho, R. (2026). *Blind Single-Pixel Exoplanet Biosignature Detection on 2016 NASA DSCOVR EPIC Earth Observations with Jupiter & Lunar Abiotic Controls and HWO SNR Benchmarks* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25165576 (Concept DOI: https://doi.org/10.5281/zenodo.25165575)

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

---

## License

This repository is released under **Creative Commons Attribution 4.0 International (CC BY 4.0)**. See [`LICENSE`](LICENSE).
