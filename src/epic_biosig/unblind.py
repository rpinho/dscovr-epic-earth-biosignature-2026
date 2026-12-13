"""Frozen unblinding, abiotic control scoring, HWO SNR degradation, and physical diagnostics.

This script is committed to git BEFORE running on the sealed 2016 Earth dataset.
All three blind models (A, B, C) receive ONLY single-pixel disk-integrated
reflectances (R_443, R_551, R_680, R_688, R_764, R_780) and timestamps (doy).
Post-unblinding physical diagnostics (land vs. ocean, clear vs. cloudy, cloud-top
pressure correlation) are computed separately as falsification checks.
"""

from __future__ import annotations

import csv
import dataclasses
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

from .calibration import LUNAR_REF
from .models import (
    DiskObservationSeries,
    degrade_series_for_hwo,
    fit_model_a,
    fit_model_b,
    fit_model_c,
)


def load_earth_csv(csv_path: Path) -> tuple[DiskObservationSeries, list[dict]]:
    """Load sealed 2016 EPIC Earth CSV into blind DiskObservationSeries + raw rows."""
    rows: list[dict] = []
    with csv_path.open("r", newline="") as fh:
        for row in csv.DictReader(fh):
            rows.append(row)
    if not rows:
        raise ValueError(f"Empty CSV: {csv_path}")

    def _col(name: str) -> np.ndarray:
        return np.array([float(r[name]) for r in rows], dtype=np.float64)

    series = DiskObservationSeries(
        doy=_col("doy"),
        r443=_col("R_443"),
        r551=_col("R_551"),
        r680=_col("R_680"),
        r688=_col("R_688"),
        r764=_col("R_764"),
        r780=_col("R_780"),
    )
    return series, rows


def run_hwo_snr_degradation(
    series: DiskObservationSeries,
    snr_grid: tuple[float, ...] = (5.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0, float("inf")),
    n_mc: int = 200,
    seed: int = 20261213,
) -> list[dict]:
    """Evaluate recovery rates of Models A, B, C under HWO single-pixel SNR degradation."""
    rng = np.random.default_rng(seed)
    curve: list[dict] = []
    for snr in snr_grid:
        n_trials = 1 if not np.isfinite(snr) else n_mc
        o2a_5sig = 0
        o2b_3sig = 0
        o2_gates = 0
        seas_p001 = 0
        seas_p01 = 0
        strong_c = 0
        lbfs: list[float] = []
        amps: list[float] = []
        for _ in range(n_trials):
            deg = degrade_series_for_hwo(series, snr_per_epoch=snr, rng=rng)
            ra = fit_model_a(deg, n_perm=0)
            rb = fit_model_b(deg)
            rc = fit_model_c(ra, rb)
            if rb.z_o2a_with_cal_sys >= 5.0:
                o2a_5sig += 1
            if rb.z_o2b_stat >= 3.0:
                o2b_3sig += 1
            if rb.passes_physical_o2_gates:
                o2_gates += 1
            if ra.p_value_f < 0.001:
                seas_p001 += 1
            if ra.p_value_f < 0.01:
                seas_p01 += 1
            if rc.classification == "BIOSIGNATURE_STRONG":
                strong_c += 1
            lbfs.append(rc.log_bf_total)
            amps.append(ra.seasonal_amp_1yr)
        curve.append(
            {
                "snr_per_epoch": "inf" if not np.isfinite(snr) else snr,
                "n_trials": n_trials,
                "o2a_zsys_ge_5_rate": o2a_5sig / n_trials,
                "o2b_zstat_ge_3_rate": o2b_3sig / n_trials,
                "o2_physical_gates_rate": o2_gates / n_trials,
                "rededge_p_lt_0p001_rate": seas_p001 / n_trials,
                "rededge_p_lt_0p01_rate": seas_p01 / n_trials,
                "biosig_strong_rate": strong_c / n_trials,
                "median_ln_bf": float(np.median(lbfs)),
                "median_seasonal_amp": float(np.median(amps)),
            }
        )
    return curve


def run_physical_diagnostics(rows: list[dict], series: DiskObservationSeries) -> dict:
    """Post-unblinding physical falsification diagnostics using L2 metadata (NOT blind inputs)."""
    doy = series.doy
    months = np.array([int(r["month"][-2:]) for r in rows])
    nh_summer = (months >= 6) & (months <= 8)
    nh_winter = (months == 12) | (months <= 2)

    def _ndvi_pair(k680: str, k780: str, mask: np.ndarray | None = None) -> tuple[float, int]:
        vals = []
        for i, r in enumerate(rows):
            if mask is not None and not mask[i]:
                continue
            if r[k680] != "" and r[k780] != "":
                r6 = float(r[k680])
                r7 = float(r[k780])
                if r6 > 0 and r7 > 0:
                    vals.append((r7 - r6) / (r7 + r6))
        if not vals:
            return float("nan"), 0
        return float(np.mean(vals)), len(vals)

    nh_land_sum, n_ls = _ndvi_pair("diag_nh_land_R_680", "diag_nh_land_R_780", nh_summer)
    nh_land_win, n_lw = _ndvi_pair("diag_nh_land_R_680", "diag_nh_land_R_780", nh_winter)
    ocean_sum, n_os = _ndvi_pair("diag_ocean_R_680", "diag_ocean_R_780", nh_summer)
    ocean_win, n_ow = _ndvi_pair("diag_ocean_R_680", "diag_ocean_R_780", nh_winter)

    # Clear vs. cloudy O2-A depth
    def _o2a_pair(k764: str, k780: str) -> tuple[float, int]:
        vals = []
        for r in rows:
            if r[k764] != "" and r[k780] != "":
                r64, r80 = float(r[k764]), float(r[k780])
                if r64 > 0 and r80 > 0:
                    vals.append(1.0 - r64 / r80)
        return (float(np.mean(vals)), len(vals)) if vals else (float("nan"), 0)

    clear_o2a, n_clr = _o2a_pair("diag_clear_R_764", "diag_clear_R_780")
    cloudy_o2a, n_cld = _o2a_pair("diag_cloudy_R_764", "diag_cloudy_R_780")

    # Correlation between blind D_O2A and L2 A-band cloud-top pressure
    ctp_vals, da_vals = [], []
    for i, r in enumerate(rows):
        if r["diag_A_ctp_mb"] != "":
            ctp_vals.append(float(r["diag_A_ctp_mb"]))
            da_vals.append(float(series.d_o2a[i]))
    r_ctp, p_ctp = stats.pearsonr(ctp_vals, da_vals) if len(ctp_vals) > 5 else (np.nan, np.nan)

    # Correlation between blind NDVI_disk and L2 land_fraction / cloud_fraction
    land_f = np.array([float(r["diag_land_frac"]) for r in rows])
    cloud_f = np.array([float(r["diag_cloud_frac"]) for r in rows])
    r_ndvi_land, p_ndvi_land = stats.pearsonr(series.ndvi, land_f)
    r_ndvi_cloud, p_ndvi_cloud = stats.pearsonr(series.ndvi, cloud_f)

    # Monthly mean NDVI_disk and D_O2A
    monthly = {}
    for m in range(1, 13):
        mm = months == m
        if np.any(mm):
            monthly[f"2016-{m:02d}"] = {
                "n": int(np.sum(mm)),
                "mean_ndvi": round(float(np.mean(series.ndvi[mm])), 5),
                "mean_d_o2a": round(float(np.mean(series.d_o2a[mm])), 5),
                "mean_d_o2b": round(float(np.mean(series.d_o2b[mm])), 5),
                "mean_land_frac": round(float(np.mean(land_f[mm])), 4),
                "mean_cloud_frac": round(float(np.mean(cloud_f[mm])), 4),
            }

    return {
        "nh_land_ndvi_summer_JJA": {"mean": round(nh_land_sum, 5), "n": n_ls},
        "nh_land_ndvi_winter_DJF": {"mean": round(nh_land_win, 5), "n": n_lw},
        "nh_land_seasonal_contrast": round(nh_land_sum - nh_land_win, 5),
        "ocean_ndvi_summer_JJA": {"mean": round(ocean_sum, 5), "n": n_os},
        "ocean_ndvi_winter_DJF": {"mean": round(ocean_win, 5), "n": n_ow},
        "ocean_seasonal_contrast": round(ocean_sum - ocean_win, 5),
        "clear_sky_d_o2a": {"mean": round(clear_o2a, 5), "n": n_clr},
        "cloudy_sky_d_o2a": {"mean": round(cloudy_o2a, 5), "n": n_cld},
        "clear_minus_cloudy_d_o2a": round(clear_o2a - cloudy_o2a, 5),
        "corr_blind_d_o2a_vs_L2_A_ctp_mb": {"r": round(float(r_ctp), 4), "p": float(p_ctp)},
        "corr_blind_ndvi_vs_L2_land_frac": {"r": round(float(r_ndvi_land), 4), "p": float(p_ndvi_land)},
        "corr_blind_ndvi_vs_L2_cloud_frac": {"r": round(float(r_ndvi_cloud), 4), "p": float(p_ndvi_cloud)},
        "monthly_summary": monthly,
    }


def score_earth_vs_shuffled(series: DiskObservationSeries, n_shuf: int = 1000, seed: int = 20261213) -> dict:
    """Empirical shuffled-season null directly on the real Earth 2016 observations."""
    rng = np.random.default_rng(seed)
    n = series.n
    real_a = fit_model_a(series, n_perm=2000, seed=seed)
    shuf_amps = np.empty(n_shuf)
    shuf_f = np.empty(n_shuf)
    for i in range(n_shuf):
        perm = rng.permutation(n)
        s_shuf = DiskObservationSeries(
            doy=series.doy[perm],
            r443=series.r443,
            r551=series.r551,
            r680=series.r680,
            r688=series.r688,
            r764=series.r764,
            r780=series.r780,
        )
        ra_s = fit_model_a(s_shuf, n_perm=0)
        shuf_amps[i] = ra_s.seasonal_amp_1yr
        shuf_f[i] = ra_s.f_stat_seasonal
    emp_p_amp = float((np.sum(shuf_amps >= real_a.seasonal_amp_1yr) + 1) / (n_shuf + 1))
    emp_p_f = float((np.sum(shuf_f >= real_a.f_stat_seasonal) + 1) / (n_shuf + 1))
    return {
        "n_shuffles": n_shuf,
        "real_amp_1yr": real_a.seasonal_amp_1yr,
        "shuffled_amp_median": float(np.median(shuf_amps)),
        "shuffled_amp_p99": float(np.percentile(shuf_amps, 99)),
        "empirical_p_amp": emp_p_amp,
        "empirical_p_f": emp_p_f,
    }


def main() -> None:
    csv_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/blinded_earth_2016.csv")
    jup_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("results/jupiter_abiotic_control.json")
    out_path = Path(sys.argv[3]) if len(sys.argv) > 3 else Path("results/unblinded_earth_2016.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)

    sha = hashlib.sha256(csv_path.read_bytes()).hexdigest()
    series, rows = load_earth_csv(csv_path)

    res_a = fit_model_a(series, n_perm=2000, seed=20261213)
    res_b = fit_model_b(series)
    res_c = fit_model_c(res_a, res_b)

    shuf = score_earth_vs_shuffled(series, n_shuf=1000, seed=20261213)
    hwo = run_hwo_snr_degradation(series, n_mc=200, seed=20261213)
    diag = run_physical_diagnostics(rows, series)
    jup = json.loads(jup_path.read_text()) if jup_path.exists() else {}

    out = {
        "data_sha256": sha,
        "n_granules": series.n,
        "total_epic_pixels": int(sum(int(r["n_pixels_valid"]) for r in rows)),
        "model_a": dataclasses.asdict(res_a),
        "model_b": dataclasses.asdict(res_b),
        "model_c": dataclasses.asdict(res_c),
        "shuffled_season_control_on_real_earth": shuf,
        "abiotic_controls": {
            "jupiter_epic_l1b": jup,
            "lunar_epic_calibration_ref": LUNAR_REF,
        },
        "hwo_snr_degradation_curve": hwo,
        "post_unblinding_physical_diagnostics": diag,
    }
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"UNBLINDED RESULTS WRITTEN TO {out_path}")
    print(f"  N granules = {series.n}, total pixels = {out['total_epic_pixels']:,}, SHA256 = {sha[:16]}...")
    print(
        f"  Model A (Red-Edge): mean_NDVI={res_a.mean_ndvi:+.4f}, A_1yr={res_a.seasonal_amp_1yr:.4f}, "
        f"peak_DOY={res_a.seasonal_peak_doy:.1f}, F={res_a.f_stat_seasonal:.2f}, "
        f"p_F={res_a.p_value_f:.3e}, p_perm={res_a.perm_p_value:.4f}, dBIC={res_a.delta_bic_seasonal:+.2f}"
    )
    print(
        f"  Model B (O2 A+B)  : D_A={res_b.mean_d_o2a:.4f} (Z_stat={res_b.z_o2a_stat:.1f}, Z_sys={res_b.z_o2a_with_cal_sys:.1f}), "
        f"D_B={res_b.mean_d_o2b:.4f} (Z_stat={res_b.z_o2b_stat:.1f}, Z_sys={res_b.z_o2b_with_cal_sys:.1f}), "
        f"A/B={res_b.ratio_a_over_b:.2f}, r_AB={res_b.corr_o2a_o2b:.3f} (p={res_b.corr_p_value:.2e}), "
        f"passes_gates={res_b.passes_physical_o2_gates}"
    )
    print(
        f"  Model C (Joint)   : lnBF_total={res_c.log_bf_total:+.2f} "
        f"(O2A={res_c.log_bf_o2a:+.1f}, O2B={res_c.log_bf_o2b:+.1f}, "
        f"Seas={res_c.log_bf_seasonal_rededge:+.1f}, Cov={res_c.log_bf_o2_covar:+.1f}) -> {res_c.classification}"
    )


if __name__ == "__main__":
    main()
