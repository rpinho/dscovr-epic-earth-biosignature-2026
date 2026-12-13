# STATUS.md — `alien_dscovr_epic_rededge` (Lead #31)

**Last Updated (UTC):** 2026-12-13T19:58Z  
**Status:** COMPLETE (Frozen, Unblinded, Grief-Tested, Pytest-Verified, Fresh-Clone Reproducible)  
**Pre-Unblinding Freeze Commit:** `6ec019d7f18a1e6f8d79dcfb9a7f5bfd25b01a3c`  
**Sealed Target SHA-256 (`data/blinded_earth_2016.csv`):** `5488a99322970ae4b3d9bd11d9f7ec97191a17eb1b20d040b1b0d6110eb7df98`

---

## Headline Results (144 NASA DSCOVR EPIC L1B+L2 Granules, 12 Months of 2016, 777,178 Pixels)

### 1. Pre-Unblinding Null & Injection Swarm (4,500 Trials, `results/pre_unblind_nulls.json`)
- `abiotic_lunar_null` (1,000 trials): Model A `p<0.01` = `0.0070`, Model B = `0.0000`, Model C `ABIOTIC_REJECTED` = **`1.0000`** (`med lnBF = -39.64`).
- `cloud_confounded_abiotic_null` (1,000 trials, strong $\pm 15\%$ seasonal cloud cycle): Model A `p<0.01` = **`0.0080`** (after physically exact `1/R_551` cloud-dilution fix; reduced from `0.0290`!), Model B = `0.0000`, Model C `ABIOTIC_REJECTED` = **`1.0000`** (`med lnBF = -39.66`).
- `abiotic_o2_no_season_null` (1,000 trials): Model A `p<0.01` = `0.0120`, Model B = `1.0000`, Model C `STRONG` = `0.0120` (98.8% rejects abiotic O2-only false positive).
- `planted_rededge_only_injection` (500 trials): Model A = **`1.0000`**, Model B = `0.0000`, Model C `STRONG` = `0.0000`.
- `planted_full_earth_biosig_injection` (1,000 trials): Model A = **`1.0000`**, Model B = **`1.0000`**, Model C `STRONG` = **`1.0000`** (`med lnBF = +707.65`).

### 2. Unblinded 2016 Earth vs. Real DSCOVR EPIC Abiotic Controls (`results/unblinded_earth_2016.json`)
- **Model A (Blind Cloud-Regressed $\text{NDVI}_{\text{disk}}$ Seasonal Harmonic):**
  - `mean_NDVI = +0.0452`, **1-yr seasonal amplitude `A_1yr = 0.0240`**, **peak `DOY = 189.2` (July 8, boreal summer)**, `F = 5.74`, **`p_F = 2.665e-4`**, **`p_perm = 0.0005`** (2,000 permutations), `dBIC_2harm = +2.59` (post-hoc 1-harmonic `dBIC_1harm = +11.36`).
  - Empirical 1,000-shuffle null on real Earth: `shuffled_amp_median = 0.0063`, `p99 = 0.0164`, **`empirical_p = 0.0010`**.
  - Rotational 24h harmonic: `p = 0.929` (not recovered due to Sun-synchronous ~13:30 LST CloudSat sampling).
- **Model B (Blind Cloud-Marginalized $\text{O}_2$-A `764/780 nm` + $\text{O}_2$-B `688/680 nm`):**
  - **`D_O2A = 0.5998`** (`Z_stat = 125.1`, **`Z_sys = 14.0`** after NASA V03 3% calibration systematic; clear-sky extrap `0.6134` vs true L2 clear `0.6184`).
  - **`D_O2B = 0.3479`** (`Z_stat = 100.0`, **`Z_sys = 8.2`** after 3% calibration systematic).
  - **Oscillator-strength ratio:** `D_A / D_B = 1.72` (in `[1.5, 6.0]`).
  - **Cloud-path co-variation:** **`r_AB = 0.938` (`p = 2.15e-67`)**; `passes_physical_o2_gates = True`.
- **Model C (Joint Bayesian Biosignature Classifier):**
  - **`lnBF_total = +337.65`** (`O2A = +97.0`, `O2B = +32.1`, `Seas = +1.3`, `Cov = +207.3`) -> **`BIOSIGNATURE_STRONG`**.
- **Real DSCOVR EPIC Abiotic Controls:**
  - **Jupiter L1B (`Zenodo 15288683`, `2019_jupiter_l1b.h5`):** `NDVI = -0.1062`, `D_O2A = -0.1115`, `D_O2B = +0.0319` (zero $\text{O}_2$, negative red-edge).
  - **Lunar Calibration Ref (`Geogdzhayev & Marshak 2018`):** `D_O2A = +0.005 ± 0.015`, `D_O2B = -0.005 ± 0.015`, `A_1yr = 0.000`.

### 3. HWO Single-Pixel Exoplanet SNR Degradation Curve (`N=144` Epochs, 200 MC/SNR)
| Per-Epoch SNR | $\text{O}_2$-A ($Z_{\text{sys}}\ge 5$) | $\text{O}_2$ All Gates | Red-Edge ($p<0.01$) | Joint `BIOSIGNATURE_STRONG` | Median $\ln\text{BF}_{10}$ |
|---:|---:|---:|---:|---:|---:|
| 5 | 100% | 4.0% | 3.5% | 0.0% | +94.5 |
| 10 | 100% | 76.5% | 18.0% | 15.5% | +121.0 |
| 15 | 100% | **100%** | 36.0% | 36.0% | +137.4 |
| 20 | 100% | 100% | 54.5% | 54.5% | +150.8 |
| 30 | 100% | 100% | **83.5%** | **83.5%** | +181.5 |
| 50 | 100% | 100% | **98.5%** | **98.5%** | +231.5 |
| 100 | 100% | 100% | **100%** | **100%** | +295.1 |

### 4. Post-Unblinding Physical Diagnostics & Grief Decomposition
- NH Land-only NDVI: Summer `0.1524` vs Winter `0.1100` (`+0.0424` green-up); Ocean-only NDVI: Summer `-0.0051` vs Winter `+0.0005` (`-0.0056`, null!).
- Blind `D_O2A` vs NASA L2 `A_band_cloud_pressure`: **`r = +0.7406` (`p = 2.72e-26`)**.
- Blind `NDVI_disk` vs NASA L2 `land_fraction`: **`r = +0.8566` (`p = 1.23e-42`)**.
- Grief tests: Dropping June (`n=132`) retains `A_1yr = 0.0213, p_F = 4.35e-4, p_perm = 0.0010`; 12-month means (`N=12`) retain `A_1yr = 0.0248, p_F = 0.0288`; partial regression controlling for `land_frac` retains intrinsic phenology `A_1yr = 0.0111, p_F = 0.0133` (~46% intrinsic green-up, ~54% obliquity NH-continent exposure).
