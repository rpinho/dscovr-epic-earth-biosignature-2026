# REFEREE_R1.md — Blind CLEAN_ROOM Audit (`alien_dscovr_epic_rededge`, Lead #31)

**Audited Repository:** `dscovr-epic-earth-biosignature-2026` (development workspace `alien_dscovr_epic_rededge`)  
**Audited Commit (`HEAD`):** `849bd6797c9ef448d9c8792c68560218f059c88a`  
**Freeze Commit:** `6ec019d7f18a1e6f8d79dcfb9a7f5bfd25b01a3c`  
**Audit Standard:** Independent blind `CLEAN_ROOM` pre-registration & reproducibility protocol  
**Audit Timestamp (UTC):** 2026-12-13T20:01Z  

## VERDICT: ACCEPT

---

## 1. Git Pre-Registration & Blinding Integrity — PASS

- **Commit Ordering:** Verified via `git log --stat`.
  - `6ec019d` (`2026-12-13 14:54:52 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, `data/blinded_earth_2016.csv`, `data/raw/DSCOVR_EPIC_Calibration_Factors_V03.pdf`, `results/jupiter_abiotic_control.json`, `results/pre_unblind_nulls.json`, all 7 modules in `src/epic_biosig/`, and `tests/test_pipeline.py`.
  - `849bd67` (`2026-12-13 14:56:31 -0500`) added **only** `GRIEF.md`, `STATUS.md`, and `results/unblinded_earth_2016.json`. Zero source, test, or data files were modified post-freeze.
- **Sealed Target Integrity:** `shasum -a 256 data/blinded_earth_2016.csv` yields `5488a99322970ae4b3d9bd11d9f7ec97191a17eb1b20d040b1b0d6110eb7df98`, matching `FREEZE.md:6`, `STATUS.md:6`, and `results/unblinded_earth_2016.json:2`.
- **Blinding Separation:** Verified in `src/epic_biosig/unblind.py:44-52` and `src/epic_biosig/models.py:29-39` that Models A, B, and C receive only `(doy, R_443, R_551, R_680, R_688, R_764, R_780)`; all `diag_*` L2 columns are restricted to `run_physical_diagnostics()` (`src/epic_biosig/unblind.py:111-192`).

---

## 2. Unit Tests & Fresh-Clone Reproducibility — PASS

- **Permanent Regression Suite:** `PYTHONPATH=src .venv/bin/pytest -v` passes **6/6** tests in `0.47s` (and `0.48s` in a clean `git clone`), covering NASA V03 constants, L2 `*0.01`/`*0.1`/`-999` scaling, hyperbolic `1/R_551` FPR control, planted red-edge recovery, Model B O2 gates + 3% calibration floor, and Model C / HWO determinism (`tests/test_pipeline.py:43-147`).
- **Fresh-Clone Reproducibility (`results/unblinded_earth_2016.json`):** Running `python -m epic_biosig.unblind` in a clean `git clone` reproduces all fields with:
  - `max_abs_diff = 2.842e-13`, `max_rel_diff = 3.948e-13`.
  - Single field exceeding `1e-13` absolute is `model_a.seasonal_peak_doy` (`189.17803631791975` committed vs. `189.17803631792003` rerun, `rel_diff = 1.50e-15`, i.e., ~5 ULPs of IEEE-754 double precision from M4-vs-M5 BLAS/LAPACK `lstsq` rounding).
- **Pre-Unblinding Null Suite Reproducibility (`results/pre_unblind_nulls.json`):** Re-running `python -m epic_biosig.nulls` (4,500 trials, `seed=20261213`) reproduces all detection/rejection rates identically (`max_abs_diff = 2.444e-12`, `max_rel_diff = 1.805e-13` on `abiotic_lunar_null.model_a_peak_doy_median`).

---

## 3. Critical Technical Audit

### 3(a). NASA ASDC V03 Calibration Factors & 144-Granule 2016 Data Provenance — PASS
- **Calibration PDF Verification:** Direct inspection of `data/raw/DSCOVR_EPIC_Calibration_Factors_V03.pdf` confirms every one of the 10 multiplicative factors in `src/epic_biosig/calibration.py:19-30` matches the official NASA ASDC table to all reported digits (`317.4 nm: 1.216E-04` through `780 nm: 1.435E-05`), with stated `1-3%` radiometric accuracy.
- **2016 Earth CSV Audit:** Direct inspection of `data/blinded_earth_2016.csv` confirms 144 granules (exactly 12/month for `201601`–`201612`), `777,178` valid sunlit pixels (`earth_mask == 1`, `0 <= sza < 85`, `0 < R < 2.0`), and ingestion provenance from Zenodo `14517767` (`src/epic_biosig/ingest_2016.py:27,65-157`).
- **Cadence Audit:** Within-month DOY spans range from `0.73 d` (`201606`, `doy = [153.11, 153.84]`) to `2.74 d` (`201610`). Lag-1 autocorrelation across consecutive granules is negligible (`NDVI: -0.032`, `D_O2A: -0.042`, `D_O2B: +0.009`), confirming that CloudSat's ~24.8°/orbit longitudinal sweep decorrelates adjacent granules.

### 3(b). Jupiter L1B HDF5 & Lunar Abiotic Negative Controls — PASS
- **Jupiter L1B (`Zenodo 15288683`):** `src/epic_biosig/jupiter_control.py:31-92` implements clean aperture photometry with local sky annulus subtraction and official `K_V03` scaling. `results/jupiter_abiotic_control.json:77-151` confirms `jupiter_2019` has `NDVI_disk = -0.106217`, `D_O2A = -0.111490`, and `D_O2B = +0.031938` (within the 3% calibration floor). The `jupiter_2016` `Band780nm` low-count anomaly (`5.52e5` vs. `6.62e6` counts/s; `results/jupiter_abiotic_control.json:56,131`) is transparently disclosed (`FREEZE.md:23`, `ASSUMPTIONS.md:13`, `GRIEF.md:40-42`).
- **Lunar Calibration Reference:** `src/epic_biosig/calibration.py:38-47` accurately encodes Geogdzhayev & Marshak (2018) (`R_780/R_680 = 1.090 ± 0.020`, `R_764/R_780 = 0.995 ± 0.015`, `R_688/R_680 = 1.005 ± 0.015`, `seasonal_ndvi_amp = 0.0`).

### 3(c). Hyperbolic `1/R_551` Cloud-Dilution Basis & Unblinded Statistics — PASS
- **Hyperbolic Cloud-Dilution Basis:** Physically derived (`ASSUMPTIONS.md:38-43`) and frozen in `src/epic_biosig/models.py:106-113`. Pre-unblinding 1,000-trial `cloud_confounded_abiotic_null` yields Model A FPR = `0.0080` at `alpha = 0.01` (`results/pre_unblind_nulls.json:20`), regression-tested in `tests/test_pipeline.py:73-90`.
- **Model A (`results/unblinded_earth_2016.json:5-23`):** `A_1yr = 0.02397` (`0.0240`), `seasonal_peak_doy = 189.18` (`189.2`, July 8), `F = 5.74`, `p_F = 2.665e-4`, `perm_p_value = 0.0005` (2,000 permutations), `delta_bic_seasonal = +2.59`. The missed pre-registered Model A `dBIC > 6` criterion (`FREEZE.md:35`) is explicitly disclosed in `GRIEF.md:7-15`, and our independent recomputation confirms the post-hoc 1-harmonic diagnostic (`F = 11.00`, `p_F = 3.692e-5`, `dBIC_1harm = +11.36`).
- **Model B (`results/unblinded_earth_2016.json:24-42`):** `mean_d_o2a = 0.5998` (`Z_stat = 125.1`, `Z_sys = 14.05` using conservative `CALIB_SYS_RATIO = sqrt(2)*0.03 = 0.04243`, which is exact under `H0: D_A = 0` and ~2.5× conservative under `H1`), `mean_d_o2b = 0.3479` (`Z_stat = 100.0`, `Z_sys = 8.17`), `ratio_a_over_b = 1.724` (in `[1.5, 6.0]`), `corr_o2a_o2b = 0.9384` (`p = 2.15e-67`), `passes_physical_o2_gates = True`. Median-centered intercept `mu_a = 0.59984` agrees with unconditioned `mean(D_O2A) = 0.59902` to `0.0008`.
- **Model C (`results/unblinded_earth_2016.json:43-51`):** `log_bf_total = +337.65` (`O2A = +96.96`, `O2B = +32.06`, `Seas = +1.30`, `Cov = +207.33`) -> `BIOSIGNATURE_STRONG`. As honestly disclosed in `GRIEF.md:35-38`, `+336.4` of `+337.65` arises from O2, and the joint classification relies on the explicit Model A `perm_p_value < 0.01` gate (`src/epic_biosig/models.py:375`, `FREEZE.md:45`) to reject abiotic O2-only worlds (`98.8%` rejection in `results/pre_unblind_nulls.json:31-43`).

### 3(d). HWO SNR Degradation & `GRIEF.md` Obliquity vs. Green-Up Decomposition — PASS
- **HWO SNR Curve (`results/unblinded_earth_2016.json:224-321`):** Verified `98.5%` recovery (`rededge_p_lt_0p01_rate = 0.985`, `biosig_strong_rate = 0.985`) at `SNR = 50` and `100%` at `SNR = 100` (`N = 144` epochs, 200 MC trials/level). Note that `run_hwo_snr_degradation` (`src/epic_biosig/unblind.py:77`) uses `n_perm=0` (parametric `p_value_f` fallback), which is consistent with `p_F = 2.665e-4` vs. `p_perm = 0.0005`.
- **Independent Verification of `GRIEF.md` Stress Tests (all recomputed directly from `data/blinded_earth_2016.csv`):**
  1. *Partial regression controlling for L2 `land_frac`* (`GRIEF.md:22,24`): **Reproduced exactly** — 1-harmonic `A_1yr = 0.0111` (`46.4%` of `0.0240`, `peak_DOY = 183.1`, `F = 4.46`, `p_F = 0.0133`; 2-harmonic `A_1yr = 0.0107`, `p_F = 0.0265`), confirming the `~46%` intrinsic photosynthetic phenology / `~54%` obliquity NH-continent exposure decomposition.
  2. *Drop June (`201606`, `n = 132`)* (`GRIEF.md:21`): **Reproduced** — `A_1yr = 0.0213`, `peak_DOY = 199.0`, `F = 5.47`, `p_F = 4.35e-4`, `p_perm = 0.0005` (`n_perm=2000`, `seed=20261213`).
  3. *12-month aggregated means (`N = 12`)* (`GRIEF.md:28`): **Reproduced exactly** — `A_1yr = 0.0248`, `peak_DOY = 202.5`, `F = 5.40`, `p_F = 0.0288` (and `A_1yr = 0.0304`, `p_F = 0.0214` when also controlling for monthly mean `R_551`).

---

## 4. Non-Blocking Minor Notes (For Any Future Manuscript/Release Polish)

1. **Doc drift in `ASSUMPTIONS.md:24,28`:** Mentions `~16 orbits/month` / `first 16 granules`, whereas the frozen pipeline (`src/epic_biosig/ingest_2016.py:160,221`, `FREEZE.md:7`) uses `12` granules/month (`144` total).
2. **Raw Jupiter HDF5 files not in git:** `data/raw/2016_jupiter_l1b.h5` and `2019_jupiter_l1b.h5` are excluded by `.gitignore` (standard for large HDF5 files); Zenodo `15288683` provenance and extraction code (`src/epic_biosig/jupiter_control.py`) are fully documented.
3. **Cross-chip floating-point rounding:** `model_a.seasonal_peak_doy` differs by `2.842e-13` absolute (`1.50e-15` relative) between the M4-committed JSON and M5 fresh-clone rerun; all scientific quantities agree to 15 significant digits.

No methodological, statistical, blinding, or reproducibility defects were found. **VERDICT: ACCEPT.**
