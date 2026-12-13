"""Strictly blind streaming ingestion of 2016 NASA DSCOVR EPIC L1B+L2 granules.

Streams monthly .tar.gz archives from Zenodo 14517767 (2016 DSCOVR-CloudSat
Coincident Data) without storing multi-GB tarballs on disk. Writes a sealed CSV
of per-granule disk-integrated 10-band calibrated reflectances plus post-unblinding
diagnostic columns. Prints ONLY granule counts, pixel counts, and SHA-256 hash
(NEVER prints reflectance values or biosignature scores) to preserve blinding.
"""

from __future__ import annotations

import concurrent.futures
import csv
import datetime as dt
import hashlib
import io
import subprocess
import sys
import tarfile
from pathlib import Path

import h5py
import numpy as np

from .calibration import BANDS_NM, CTP_FILL_VALUE, CTP_SCALE_MB, K_V03, SZA_SCALE, VZA_SCALE

ZENODO_2016_RECORD = "14517767"
MONTHS_2016 = [f"2016{m:02d}" for m in range(1, 13)]

CSV_COLUMNS = (
    [
        "granule_id",
        "month",
        "timestamp_utc",
        "doy",
        "n_pixels_valid",
        "mean_lat",
        "mean_lon",
        "mean_sza_deg",
        "mean_vza_deg",
    ]
    + [f"R_{b}" for b in BANDS_NM]
    + [
        # Diagnostic columns (NOT used by blind exoplanet-analog models)
        "diag_cloud_frac",
        "diag_land_frac",
        "diag_ocean_frac",
        "diag_snow_frac",
        "diag_A_ctp_mb",
        "diag_B_ctp_mb",
        "diag_land_R_680",
        "diag_land_R_780",
        "diag_ocean_R_680",
        "diag_ocean_R_780",
        "diag_clear_R_764",
        "diag_clear_R_780",
        "diag_cloudy_R_764",
        "diag_cloudy_R_780",
        "diag_nh_land_R_680",
        "diag_nh_land_R_780",
    ]
)


def parse_granule_bytes(raw_bytes: bytes, month_tag: str, granule_name: str) -> dict | None:
    """Extract calibrated 10-band disk-integrated reflectances from one EPIC-CloudSat granule."""
    with h5py.File(io.BytesIO(raw_bytes), "r") as f:
        if "EPIC_L1B" not in f or "EPIC_L2" not in f:
            return None
        ts_raw = f.attrs.get("DSCOVR_time", b"")
        ts_str = ts_raw.decode("utf-8") if isinstance(ts_raw, (bytes, bytearray)) else str(ts_raw)
        try:
            t_dt = dt.datetime.strptime(ts_str.strip(), "%Y-%m-%d %H:%M:%S")
        except ValueError:
            return None
        doy = (t_dt - dt.datetime(t_dt.year, 1, 1)).total_seconds() / 86400.0 + 1.0

        l1b = f["EPIC_L1B"]
        l2 = f["EPIC_L2"]

        sza = l2["solar_zenith"][:].astype(np.float64) * SZA_SCALE
        vza = l2["sensor_zenith"][:].astype(np.float64) * VZA_SCALE
        lat = l2["DSCOVR_latitude"][:].astype(np.float64)
        lon = l2["DSCOVR_longitude"][:].astype(np.float64)
        earth_mask = l2["Earth_mask"][:]
        surf_type = l2["surface_type"][:]
        cloud_mask = l2["cloud_mask"][:]
        a_ctp_raw = l2["A_band_cloud_pressure"][:]
        b_ctp_raw = l2["B_band_cloud_pressure"][:]

        bands: dict[int, np.ndarray] = {}
        valid = (earth_mask == 1) & np.isfinite(sza) & (sza >= 0.0) & (sza < 85.0)
        for b in BANDS_NM:
            key = f"band_{b}nm_image"
            if key not in l1b:
                return None
            arr = l1b[key][:].astype(np.float64) * K_V03[b]
            bands[b] = arr
            valid &= np.isfinite(arr) & (arr > 0.0) & (arr < 2.0)

        n_valid = int(np.sum(valid))
        if n_valid < 200:
            return None

        row: dict[str, object] = {
            "granule_id": Path(granule_name).stem,
            "month": month_tag,
            "timestamp_utc": ts_str.strip(),
            "doy": round(doy, 6),
            "n_pixels_valid": n_valid,
            "mean_lat": round(float(np.mean(lat[valid])), 4),
            "mean_lon": round(float(np.mean(lon[valid])), 4),
            "mean_sza_deg": round(float(np.mean(sza[valid])), 4),
            "mean_vza_deg": round(float(np.mean(vza[valid])), 4),
        }
        for b in BANDS_NM:
            row[f"R_{b}"] = round(float(np.mean(bands[b][valid])), 7)

        # Diagnostic metadata (never fed to blind exoplanet-analog models)
        st = surf_type[valid]
        cm = cloud_mask[valid]
        lat_v = lat[valid]
        is_cloudy = (cm == 3) | (cm == 4)
        is_clear = (cm == 1) | (cm == 2)
        is_land = st == 1
        is_ocean = st == 4
        is_snow = st == 9
        is_nh_land = is_land & (lat_v > 0.0)

        row["diag_cloud_frac"] = round(float(np.mean(is_cloudy)), 5)
        row["diag_land_frac"] = round(float(np.mean(is_land)), 5)
        row["diag_ocean_frac"] = round(float(np.mean(is_ocean)), 5)
        row["diag_snow_frac"] = round(float(np.mean(is_snow)), 5)

        a_ctp = a_ctp_raw[valid]
        a_ok = (a_ctp != CTP_FILL_VALUE) & (a_ctp > 0)
        b_ctp = b_ctp_raw[valid]
        b_ok = (b_ctp != CTP_FILL_VALUE) & (b_ctp > 0)
        row["diag_A_ctp_mb"] = round(float(np.mean(a_ctp[a_ok]) * CTP_SCALE_MB), 3) if np.any(a_ok) else ""
        row["diag_B_ctp_mb"] = round(float(np.mean(b_ctp[b_ok]) * CTP_SCALE_MB), 3) if np.any(b_ok) else ""

        def _cond_mean(band_nm: int, mask: np.ndarray) -> str | float:
            if np.sum(mask) < 20:
                return ""
            return round(float(np.mean(bands[band_nm][valid][mask])), 7)

        row["diag_land_R_680"] = _cond_mean(680, is_land)
        row["diag_land_R_780"] = _cond_mean(780, is_land)
        row["diag_ocean_R_680"] = _cond_mean(680, is_ocean)
        row["diag_ocean_R_780"] = _cond_mean(780, is_ocean)
        row["diag_clear_R_764"] = _cond_mean(764, is_clear)
        row["diag_clear_R_780"] = _cond_mean(780, is_clear)
        row["diag_cloudy_R_764"] = _cond_mean(764, is_cloudy)
        row["diag_cloudy_R_780"] = _cond_mean(780, is_cloudy)
        row["diag_nh_land_R_680"] = _cond_mean(680, is_nh_land)
        row["diag_nh_land_R_780"] = _cond_mean(780, is_nh_land)
        return row


def stream_month(month_tag: str, max_granules: int = 12, cache_dir: Path | None = None) -> list[dict]:
    """Stream-extract up to max_granules valid granules from one monthly tar.gz on Zenodo."""
    if cache_dir is not None:
        cache_file = cache_dir / f"{month_tag}.csv"
        if cache_file.exists():
            with cache_file.open("r", newline="") as fh:
                cached = list(csv.DictReader(fh))
            if len(cached) >= max_granules:
                total_px = sum(int(r["n_pixels_valid"]) for r in cached[:max_granules])
                print(f"[BLIND-INGEST] {month_tag}: CACHED {max_granules} granules, {total_px:,} pixels", flush=True)
                return cached[:max_granules]

    url = f"https://zenodo.org/records/{ZENODO_2016_RECORD}/files/{month_tag}.tar.gz?download=1"
    rows: list[dict] = []
    for attempt in range(1, 4):
        proc = subprocess.Popen(
            ["curl", "-sL", "--retry", "3", "--retry-delay", "3", url],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
        )
        rows = []
        try:
            assert proc.stdout is not None
            with tarfile.open(fileobj=proc.stdout, mode="r|gz") as tf:
                for member in tf:
                    if not member.isfile() or not member.name.endswith(".nc"):
                        continue
                    ef = tf.extractfile(member)
                    if ef is None:
                        continue
                    raw = ef.read()
                    rec = parse_granule_bytes(raw, month_tag, member.name)
                    if rec is not None:
                        rows.append(rec)
                        if len(rows) >= max_granules:
                            break
        except Exception as exc:
            print(f"[WARN] {month_tag} attempt {attempt}: {len(rows)} granules ({exc})", file=sys.stderr, flush=True)
        finally:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                proc.kill()
        if len(rows) >= max_granules:
            break
        import time
        time.sleep(3 * attempt)
    if cache_dir is not None and rows:
        cache_dir.mkdir(parents=True, exist_ok=True)
        with (cache_dir / f"{month_tag}.csv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=CSV_COLUMNS)
            w.writeheader()
            w.writerows(rows)
    total_px = sum(int(r["n_pixels_valid"]) for r in rows)
    print(f"[BLIND-INGEST] {month_tag}: {len(rows)} granules, {total_px:,} valid EPIC pixels", flush=True)
    return rows


def main() -> None:
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/blinded_earth_2016.csv")
    max_per_month = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cache_dir = out_path.parent / "months"

    all_rows: list[dict] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(stream_month, m, max_per_month, cache_dir) for m in MONTHS_2016]
        for fut in futs:
            all_rows.extend(fut.result())

    all_rows.sort(key=lambda r: (float(r["doy"]), str(r["granule_id"])))
    with out_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_COLUMNS)
        w.writeheader()
        w.writerows(all_rows)

    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    total_px = sum(int(r["n_pixels_valid"]) for r in all_rows)
    print(f"[BLIND-INGEST] DONE: {len(all_rows)} granules, {total_px:,} pixels -> {out_path}")
    print(f"[BLIND-INGEST] SHA256: {sha}")


if __name__ == "__main__":
    main()
