"""Apply survey blend diagnostics to a native fit and one matching SPOC pixel file."""
import argparse
import json
from pathlib import Path

import lightkurve as lk
import numpy as np
from astropy.io import fits

from ttvsurvey.blends import centroid_offset, odd_even, secondary_depth
from ttvsurvey.lightcurves import LightCurve, detrend
from ttvsurvey.step_blends import PIXEL_ARCSEC
from ttvsurvey.timing import Ephem


def measure(result_path, lc_path, pixel_path):
    fit = json.loads(result_path.read_text())
    pixel = lk.read(pixel_path, quality_bitmask="default")
    with fits.open(lc_path) as hdus:
        header = hdus[0].header
        tic, sector = int(fit["tic_id"]), int(header["SECTOR"])
        if (tic != header["TICID"] or tic != int(pixel.targetid) or sector != pixel.sector
                or sector not in fit["sectors"] or lc_path.name not in fit["products"]):
            raise ValueError("Pixel file, SPOC light curve and fitted identity must match")
        ra, dec = header["RA_OBJ"], header["DEC_OBJ"]
        ra_pixel, dec_pixel = pixel.wcs.all_world2pix(ra, dec, 0)
        data = hdus[1].data
        good = lk.utils.TessQualityFlags.create_quality_mask(data["QUALITY"], "default")
        good &= np.isfinite(data["TIME"]) & np.isfinite(data["PDCSAP_FLUX"])
        time, flux = data["TIME"][good], data["PDCSAP_FLUX"][good]
    eph = Ephem(fit["found_period"], fit["tls_t0"], fit["tls_duration_days"])
    curve = LightCurve(time, flux / np.median(flux), np.full(len(time), sector), np.array([]), {})
    flat = detrend(curve, [eph], eph.duration)
    args = time, flat, eph.period, eph.t0, eph.duration
    dist = np.abs((pixel.time.value - eph.t0 + eph.period / 2) % eph.period - eph.period / 2)
    inside = dist < 0.4 * eph.duration
    outside = (dist > eph.duration) & (dist < 3 * eph.duration)
    offset = centroid_offset(pixel.flux.value, inside, outside, (float(ra_pixel), float(dec_pixel)))
    return dict(tic_id=tic, sector=sector, pixel_file=pixel_path.name, lc_file=lc_path.name,
                fit_period_days=eph.period, fit_t0_btjd=eph.t0, fit_duration_days=eph.duration,
                target_ra=ra, target_dec=dec, pixel_cadences_in=int(inside.sum()),
                pixel_cadences_out=int(outside.sum()), centroid_offset_arcsec=offset * PIXEL_ARCSEC,
                **odd_even(*args), **secondary_depth(*args))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("fit", "lc", "pixels"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    checks = measure(args.fit, args.lc, args.pixels)
    (args.fit.parent / f"blend_s{checks['sector']:03d}.json").write_text(json.dumps(checks, indent=2) + "\n")
