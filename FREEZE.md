# FREEZE.md — Pre-Unblinding Protocol & Lock (`alien_dscovr_epic_rededge`)

**Status:** FROZEN PRIOR TO UNBLINDING  
**Timestamp (UTC):** 2026-12-13T19:55Z  
**Sealed Target File:** `data/blinded_earth_2016.csv`  
**Sealed Target SHA-256:** `5488a99322970ae4b3d9bd11d9f7ec97191a17eb1b20d040b1b0d6110eb7df98`  
**Target Coverage:** 144 NASA DSCOVR EPIC L1B+L2 granules (12/month × 12 months of 2016), **777,178 valid sunlit-Earth pixels** (strictly uninspected prior to this commit).

---

## 1. Exact Public Data Provenance

1. **Earth Target Observations (Blinded until after this commit):**
   - **Archive:** Zenodo `14517767` (*2016 DSCOVR - CloudSat Coincident Data*, DOI `10.5281/zenodo.14517767`), files `201601.tar.gz` through `201612.tar.gz`.
   - **Contents:** Official NASA `epic_1b_*_03.h5` (all 10 wavelengths: `317, 325, 340, 388, 443, 551, 680, 688, 764, 780 nm` in `counts/second`) paired with `DSCOVR_EPIC_L2_CLOUD_03` (`solar_zenith`, `sensor_zenith`, `Earth_mask`, `surface_type`, `cloud_mask`, `A_band_cloud_pressure`, `B_band_cloud_pressure`).
   - **Blinding Boundary:** Models A, B, and C receive **ONLY** single-pixel disk-integrated calibrated reflectances `(R_443, R_551, R_680, R_688, R_764, R_780)` and timestamps (`doy`). L2 surface/cloud columns are withheld from all three models and used solely for post-unblinding physical falsification diagnostics.
2. **Official Radiometric Calibration:**
   - **Source:** NASA ASDC `DSCOVR_EPIC_Calibration_Factors_V03.pdf` (`https://asdc.larc.nasa.gov/documents/dscovr/DSCOVR_EPIC_Calibration_Factors_V03.pdf`), saved in `data/raw/DSCOVR_EPIC_Calibration_Factors_V03.pdf`.
   - **Accuracy:** 1–3% per channel; worst-case uncorrelated band-ratio systematic $\sigma_{\text{cal}} = \sqrt{2} \times 0.03 = 0.04243$ is explicitly propagated in Models B and C.
3. **Real Abiotic Negative Controls (Same DSCOVR EPIC Instrument):**
   - **Jupiter L1B (`Zenodo 15288683`):** `2016_jupiter_l1b.h5` & `2019_jupiter_l1b.h5` (10-wavelength 2048×2048 co-added L1B images). Extracted pre-unblinding in `results/jupiter_abiotic_control.json`:
     - `jupiter_2019`: $\text{NDVI}_{\text{disk}} = -0.1062$, $D_{\text{O2A}}(764/780) = -0.1115$, $D_{\text{O2B}}(688/680) = +0.0319$ (within 3% calibration floor).
     - `jupiter_2016`: $D_{\text{O2B}} = -0.0769$ (`Band780nm` has a known low-count exposure anomaly in 2016).
   - **Lunar Calibration Reference:** Geogdzhayev & Marshak (2018, *AMT* 11, 359–368): smooth abiotic silicate red slope $R_{780}/R_{680} = 1.090 \pm 0.020$ with zero seasonal cycle, $R_{764}/R_{780} = 0.995 \pm 0.015$, $R_{688}/R_{680} = 1.005 \pm 0.015$.

---

## 2. Frozen Pre-Registered Models & Hypotheses

All three models are frozen in `src/epic_biosig/models.py`:

1. **Model A (`fit_model_a`) — Cloud-Regressed $\text{NDVI}_{\text{disk}}$ Seasonal Harmonic & Rotational Model:**
   - Null cloud/albedo basis: $X_{\text{null}} = [1,\; R_{551}-\bar{R}_{551},\; R_{551}^{-1}-\overline{R_{551}^{-1}},\; R_{443}/R_{680}-\overline{R_{443}/R_{680}}]$ (includes the physically exact hyperbolic $1/R_{551}$ cloud-dilution term).
   - Seasonal harmonic basis: adds 1-yr and 2nd annual harmonics ($\cos/\sin(\omega_{\text{yr}} t)$, $\cos/\sin(2\omega_{\text{yr}} t)$).
   - **Pre-registered detection criterion:** Seasonal F-test $p_F < 0.01$, permutation $p_{\text{perm}} < 0.01$ (2,000 permutations), $\Delta\text{BIC} > 6$, and boreal-summer peak phase $\text{DOY}_{\text{peak}} \in [135, 265]$.
2. **Model B (`fit_model_b`) — Cloud-Marginalized Molecular $\text{O}_2$-A (`764/780 nm`) & $\text{O}_2$-B (`688/680 nm`) Band-Depth Model:**
   - Regresses $D_A = 1 - R_{764}/R_{780}$ and $D_B = 1 - R_{688}/R_{680}$ on centered continuum brightness $R_{551}$ and extrapolates clear-sky depth at the 10th brightness percentile.
   - **Pre-registered physical $\text{O}_2$ gates (`passes_physical_o2_gates`):**
     1. $Z_{\text{O2A}}^{\text{sys}} > 3.0$ (including 3% per-band calibration systematic $\sigma_{\text{cal}} = 0.04243$),
     2. $Z_{\text{O2B}}^{\text{stat}} > 3.0$ and $\mu_B > 0.02$,
     3. Physical oscillator-strength ratio $D_A / D_B \in [1.5, 6.0]$,
     4. Positive cloud-path co-variation $\text{Corr}(D_A, D_B) > 0.2$ ($p < 0.01$).
3. **Model C (`fit_model_c`) — Joint Bayesian Biosignature Classifier + HWO SNR Degradation Curve:**
   - Exact marginalized $\ln \text{BF}_{10} = \ln\text{BF}_{\text{O2A}} + \ln\text{BF}_{\text{O2B}} + \ln\text{BF}_{\text{seas}} + \ln\text{BF}_{\text{covar}}$.
   - **Pre-registered classification:** `BIOSIGNATURE_STRONG` iff $\ln\text{BF}_{10} \ge 10.0$ AND `Model B` passes all physical $\text{O}_2$ gates AND `Model A` $p_{\text{perm}} < 0.01$.
   - **HWO Degradation Curve:** Deterministic Monte Carlo (`n_mc=200`, `seed=20261213`) over per-epoch $\text{SNR} \in \{5, 10, 15, 20, 30, 50, 100, \infty\}$.

---

## 3. Pre-Unblinding Null & Injection Swarm Verification (4,500 Trials)

Executed on M4 (`results/pre_unblind_nulls.json`, `seed=20261213`, $N=360$ obs/trial):

| Suite | Trials | Model A ($p<0.01$) | Model B ($\text{O}_2$ gates) | Model C (`STRONG`) | Model C (`REJECTED`) | Median $\ln\text{BF}_{10}$ |
|---|---:|---:|---:|---:|---:|---:|
| `abiotic_lunar_null` | 1,000 | **0.0070** | **0.0000** | **0.0000** | **1.0000** | **-39.64** |
| `cloud_confounded_abiotic_null` | 1,000 | **0.0080** | **0.0000** | **0.0000** | **1.0000** | **-39.66** |
| `abiotic_o2_no_season_null` | 1,000 | **0.0120** | **1.0000** | **0.0120** | **0.0000** | **+373.38** |
| `planted_rededge_only_injection` | 500 | **1.0000** | **0.0000** | **0.0000** | **0.0000** | **+292.79** |
| `planted_full_earth_biosig_injection` | 1,000 | **1.0000** | **1.0000** | **1.0000** | **0.0000** | **+707.65** |

*Note:* The `1/R_551` hyperbolic cloud-dilution fix reduced `cloud_confounded_abiotic_null` Model A FPR from `0.0290` to `0.0080` prior to freeze. All 6 permanent `pytest` regression tests pass.
