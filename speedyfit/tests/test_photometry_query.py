import pytest
from speedyfit.photometry_query import get_parallax


def test_get_parallax():
    # Gaia DR4 parallax of BD+34 1543 (source 891401431287038848), no zero point correction applied.
    plx, e_plx = get_parallax('BD+34 1543', radius=3)

    assert plx == pytest.approx(5.348216, abs=1e-5)
    assert e_plx == pytest.approx(0.016917, abs=1e-5)
