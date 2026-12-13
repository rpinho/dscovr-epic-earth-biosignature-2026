# GRIEF.md — Harsh Referee Attack & Stress-Test Audit (`alien_dscovr_epic_rededge`)

This document attacks our own unblinded result (`results/unblinded_earth_2016.json`, frozen at commit `6ec019d`) as the harshest possible *ApJ* / *Nature Astronomy* referee would, reporting every weakness, confounder, failed sub-metric, and sensitivity test with exact numbers.

---

## Attack 1: "Your frozen Model A missed your own pre-registered $\Delta\text{BIC} > 6$ threshold!"
- **Verdict:** **VALID CRITICISM — DISCLOSED.**
- **Exact numbers:** In `FREEZE.md`, we pre-registered `p_F < 0.01`, `p_perm < 0.01`, `dBIC > 6`, and `peak_DOY in [135, 265]`.
  - Unblinded frozen Model A (2-harmonic: 1-yr + 2nd harmonic, $N=144$):
    - `p_F = 2.665e-4` (**PASS**),
    - `p_perm = 0.0005` (2,000 permutations, **PASS**),
    - `peak_DOY = 189.2` (July 8, **PASS**),
    - `delta_bic_seasonal = +2.59` (**BELOW** pre-registered `> 6`!).
- **Root cause (post-hoc diagnostic, not used to alter frozen verdict):** Earth's 2nd annual harmonic is tiny (`seasonal_amp_2yr = 0.0053` vs `seasonal_amp_1yr = 0.0240`), so adding 2 unnecessary parameters incurred a $2 \ln(144) = 9.94$ BIC penalty. Fitting the 1-harmonic-only seasonal model yields `F = 11.00`, `p_F = 3.69e-5`, and **`dBIC_1harm = +11.36`**. We report the frozen `+2.59` as primary and `+11.36` strictly as a post-hoc diagnostic.

## Attack 2: "Your seasonal NDVI cycle is just seasonal land-fraction / obliquity exposure (plus a June outlier!), not intrinsic vegetation green-up!"
- **Verdict:** **PARTIALLY TRUE — QUANTITATIVELY DECOMPOSED.**
- **Evidence:** In `post_unblinding_physical_diagnostics`, `mean_land_frac` increases from `0.16–0.17` in Jan–Feb to `0.31–0.57` in Jun–Sep (with a June peak of `0.5682` in our 12-granule CloudSat sample), because boreal summer illuminates Earth's Northern Hemisphere (68% of global land area).
- **Stress Tests:**
  1. **Drop June (`2016-06`, `n=132`):** Model A still strongly recovers the seasonal red-edge: `A_1yr = 0.0213`, `peak_DOY = 199.0` (July 18), `F = 5.47`, `p_F = 4.35e-4`, `p_perm = 0.0010`. Not driven by June!
  2. **Partial regression controlling for L2 `land_frac`:** Conditioning on exact L2 `land_frac` reduces `A_1yr` from `0.0240` to **`0.0111`** (`peak_DOY = 183.1`, `F = 4.46`, **`p_F = 0.0133`**).
  3. **Direct NH-land vs. Ocean contrast:** NH land-only pixels show `NDVI_JJA = +0.1524` vs. `NDVI_DJF = +0.1100` (`+0.0424` green-up), whereas ocean-only pixels show `NDVI_JJA = -0.0051` vs. `NDVI_DJF = +0.0005` (`-0.0056`, zero/negative).
- **Honest Physical Conclusion:** On an oblique Earth-like exoplanet, ~46% (`0.0111`) of the blind disk-integrated seasonal red-edge amplitude is **intrinsic photosynthetic phenology**, and ~54% (`0.0129`) is **seasonal obliquity exposure of vegetated NH continents**. Both vanish on an ocean-only or abiotic planet, but an exoplanet observer cannot separate them from single-pixel photometry alone without a rotational/obliquity prior.

## Attack 3: "Within-month clustering in CloudSat granules inflates your granule-level $p$-value via synoptic autocorrelation!"
- **Verdict:** **VALID CONCERN — TESTED BY MONTHLY AGGREGATION.**
- **Stress Test:** Collapsing all 144 granules (777,178 pixels) into just **12 independent monthly means** (`N=12`, zero within-month autocorrelation) yields `A_1yr = 0.0248`, `peak_DOY = 202.5` (July 21), `F = 5.40`, **`p_F = 0.0288`**. Thus the seasonal cycle survives complete removal of within-month correlation, though with lower statistical power ($p = 0.029$ vs. $2.7\times 10^{-4}$).

## Attack 4: "CloudSat coincident curtains are not true 2D full-disk exoplanet integrations, and your 24h rotational test failed (`p = 0.929`)!"
- **Verdict:** **VALID LIMITATION — DISCLOSED.**
- **Exact numbers:** Model A's 24-hour rotational harmonic returned `rotational_amp_24h = 0.0021`, `F = 0.073`, **`p = 0.929`** (null!).
- **Why:** CloudSat is a Sun-synchronous ~13:30 LST meridional curtain, not a continuous 24h full-disk cadence from L1; sampling 12 granules/month across 12 months (~1.5 days/month) does not maintain coherent 24h diurnal phase across the year, and single meridional tracks have much higher land/ocean variance (`sd_ndvi = 0.0586`) than full-disk 2D averages. Conversely, this makes our seasonal red-edge recovery **harder** than on full-disk 2D EPIC imagery, and lower mean SZA at 13:30 LST makes our $\text{O}_2$ depths slightly **shallower (more conservative)** than full-disk limb-weighted averages.

## Attack 5: "Your Model C $\ln\text{BF}_{10} = +337.65$ is dominated by $\text{O}_2$ (`+336.4`) and barely cares about the red-edge (`+1.3`)!"
- **Verdict:** **COMPLETELY TRUE — CRITICAL DISCLOSURE.**
- **Exact breakdown:** `log_bf_o2a = +97.0`, `log_bf_o2b = +32.1`, `log_bf_o2_covar = +207.3`, `log_bf_seasonal_rededge = +1.30`.
- **Why:** Even with the conservative 3% calibration systematic floor ($\sigma_{\text{cal}} = 0.0424$), Earth's $\text{O}_2$-A (`0.600`, $14.0\sigma_{\text{sys}}$) and $\text{O}_2$-B (`0.348`, $8.2\sigma_{\text{sys}}$) bands and their cloud-path co-variation (`r = 0.938`, $p = 2.15\times 10^{-67}$) are overwhelmingly stronger signals than the 2% disk-integrated seasonal red-edge (`0.024`). That is why Model C's `BIOSIGNATURE_STRONG` classification explicitly **gates** on Model A (`p_perm < 0.01`) in addition to $\ln\text{BF}_{10} \ge 10$ and Model B's physical $\text{O}_2$ gates — preventing an abiotic $\text{O}_2$-only planet from being called a photosynthetic biosphere (`98.8%` rejection of `abiotic_o2_no_season_null` in our 1,000-trial null suite).

## Attack 6: "Your 2016 Jupiter L1B control had a `Band780nm` anomaly!"
- **Verdict:** **DISCLOSED.**
- **Exact numbers:** In `Zenodo 15288683`, `2016_jupiter_l1b.h5` has anomalously low `Band780nm` net counts (`5.52e5` vs. `6.62e6` in `2019_jupiter_l1b.h5`), making `jupiter_2019` the primary clean DSCOVR EPIC abiotic planet control (`NDVI = -0.1062`, `D_O2A = -0.1115`, `D_O2B = +0.0319`), complemented by the published NASA EPIC Lunar calibration reference (`Geogdzhayev & Marshak 2018`: `D_O2A = +0.005 ± 0.015`, `D_O2B = -0.005 ± 0.015`, `A_1yr = 0.000`).
