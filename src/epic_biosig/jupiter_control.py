"""Extract disk-integrated 10-wavelength abiotic negative control from DSCOVR EPIC Jupiter L1B.

Source:
    Zenodo 15288683 ("DSCOVR/EPIC 10 wavelength views of Jupiter")
    2016_jupiter_l1b.h5 and 2019_jupiter_l1b.h5 (2048x2048 co-added L1B images).

Method:
    1. Locate Jupiter's centroid in each band independently (or using Band680nm bright
       disk mask above background + 10*MAD, with local background annulus subtraction).
    2. Integrate total counts/second within a fixed circular aperture around Jupiter's
       disk centroid, subtract local sky annulus median, and multiply by official NASA
       EPIC V03 calibration factors K_V03[band_nm].
    3. Compute abiotic control ratios: NDVI_jupiter = (R_780 - R_680)/(R_780 + R_680),
       D_O2A = 1 - R_764/R_780, D_O2B = 1 - R_688/R_680.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import h5py
import numpy as np

from .calibration import BANDS_NM, K_V03

JUPITER_KEY_MAP = {b: (f"Band318nm" if b == 317 else f"Band{b}nm") for b in BANDS_NM}


def extract_jupiter_spectrum(h5_path: Path, r_ap: int = 12, r_in: int = 20, r_out: int = 35) -> dict:
    """Aperture photometry of spatially resolved Jupiter disk in EPIC L1B 2048x2048 image."""
    band_flux: dict[int, float] = {}
    band_refl_rel: dict[int, float] = {}
    band_centroid: dict[int, tuple[float, float]] = {}

    with h5py.File(h5_path, "r") as f:
        for b in BANDS_NM:
            img = f[JUPITER_KEY_MAP[b]]["Image"][:].astype(np.float64)
            # Replace NaNs/infs
            finite = np.isfinite(img)
            if not np.any(finite):
                raise ValueError(f"No finite pixels in {h5_path} band {b}")
            med_bg = float(np.median(img[finite]))
            # Restrict search to central 512x512 box (Jupiter is near center of 2048x2048 CCD)
            sub = img[768:1280, 768:1280]
            sub_clean = np.where(np.isfinite(sub), sub, med_bg)
            peak_idx = np.unravel_index(int(np.argmax(sub_clean)), sub_clean.shape)
            cy0 = 768 + peak_idx[0]
            cx0 = 768 + peak_idx[1]

            # Refine centroid on 25x25 cutout above background
            y0, y1 = max(0, cy0 - 15), min(img.shape[0], cy0 + 16)
            x0, x1 = max(0, cx0 - 15), min(img.shape[1], cx0 + 16)
            cut = np.where(np.isfinite(img[y0:y1, x0:x1]), img[y0:y1, x0:x1], med_bg)
            w = np.maximum(cut - med_bg, 0.0)
            yy, xx = np.mgrid[y0:y1, x0:x1]
            w_sum = float(np.sum(w))
            cy = float(np.sum(yy * w) / w_sum) if w_sum > 0 else float(cy0)
            cx = float(np.sum(xx * w) / w_sum) if w_sum > 0 else float(cx0)
            band_centroid[b] = (round(cy, 2), round(cx, 2))

            # Aperture + local sky annulus
            ya0, ya1 = max(0, int(cy) - r_out - 2), min(img.shape[0], int(cy) + r_out + 3)
            xa0, xa1 = max(0, int(cx) - r_out - 2), min(img.shape[1], int(cx) + r_out + 3)
            patch = img[ya0:ya1, xa0:xa1]
            yp, xp = np.mgrid[ya0:ya1, xa0:xa1]
            dist2 = (yp - cy) ** 2 + (xp - cx) ** 2
            ann_mask = (dist2 >= r_in**2) & (dist2 <= r_out**2) & np.isfinite(patch)
            ap_mask = (dist2 <= r_ap**2) & np.isfinite(patch)
            sky = float(np.median(patch[ann_mask])) if np.any(ann_mask) else med_bg
            net_counts = float(np.sum(patch[ap_mask] - sky))
            band_flux[b] = net_counts
            band_refl_rel[b] = net_counts * K_V03[b]

    r680 = band_refl_rel[680]
    r688 = band_refl_rel[688]
    r764 = band_refl_rel[764]
    r780 = band_refl_rel[780]

    return {
        "file": h5_path.name,
        "centroids_yx": {str(k): v for k, v in band_centroid.items()},
        "net_counts_per_sec": {str(k): round(v, 3) for k, v in band_flux.items()},
        "calibrated_rel_reflectance": {str(k): round(v, 6) for k, v in band_refl_rel.items()},
        "ndvi_disk": round(float((r780 - r680) / (r780 + r680)), 6),
        "r780_over_r680": round(float(r780 / r680), 6),
        "d_o2a_764_780": round(float(1.0 - r764 / r780), 6),
        "d_o2b_688_680": round(float(1.0 - r688 / r680), 6),
        "r764_over_r780": round(float(r764 / r780), 6),
        "r688_over_r680": round(float(r688 / r680), 6),
    }


def main() -> None:
    raw_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("data/raw")
    out_path = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("results/jupiter_abiotic_control.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out = {}
    for yr in ("2016", "2019"):
        p = raw_dir / f"{yr}_jupiter_l1b.h5"
        if p.exists():
            out[f"jupiter_{yr}"] = extract_jupiter_spectrum(p)
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
