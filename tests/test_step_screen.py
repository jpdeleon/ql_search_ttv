import pandas as pd
import pytest

from ttvsurvey import step_screen


def products(periods, gaia="1"):
    return pd.DataFrame(
        [
            {"gaia_dr3_id": gaia, "sector": s, "period": p, "sde": 10.0 + s,
             "t0": 1.0 * s, "duration": 0.1}
            for s, p in enumerate(periods, 1)
        ]
    )


def star():
    return next(pd.DataFrame([{"gaia_dr3_id": "1", "tic_id": 7, "period": 5.2, "ra": 1.0, "dec": 2.0}]).itertuples())


def test_locate_images_the_three_strongest_matching_sectors(monkeypatch):
    used = []

    def offset(ra, dec, product):
        used.append(product.sector)
        return 70.0

    monkeypatch.setattr(step_screen, "image_offset", offset)

    record = step_screen.locate(star(), products([5.2, 5.2, 5.2, 5.2, 9.0]))

    assert used == [4, 3, 2]
    assert record["position"] == "off_target"
    assert record["offsets_arcsec"] == "70.0 70.0 70.0"


def test_locate_records_a_failed_download(monkeypatch):
    def broken(ra, dec, product):
        raise OSError("no cutout")

    monkeypatch.setattr(step_screen, "image_offset", broken)

    record = step_screen.locate(star(), products([5.2, 5.2]))

    assert record["position"] == "failed: OSError"


@pytest.mark.parametrize(
    "name, matches",
    [
        ("GaiaDR3123_s06_qlp_sc_tls.h5", True),
        ("GaiaDR3123_s06_qlp_sc_e1800_tls.h5", True),
        ("GaiaDR3123_sall_qlp_sc_e200_tls.h5", False),
    ],
)
def test_only_single_sector_searches_are_screened(name, matches):
    assert bool(step_screen.PRODUCT_NAME.search(name)) is matches


def test_cutout_must_be_centred_on_the_target():
    step_screen.check_centred(5.4, 4.7)

    with pytest.raises(ValueError, match="not centred"):
        step_screen.check_centred(9.0, 2.0)
    with pytest.raises(ValueError, match="not centred"):
        step_screen.check_centred(float("nan"), 5.0)
