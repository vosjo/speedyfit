import numpy as np
import pytest

from astropy.table import Table

from speedyfit import filters
from speedyfit.gaia import archive, photometry as gaia_photometry
from speedyfit.photometry_query import drop_superseded_gaia


def _fake_row(**values):
    table = Table({k: [v] for k, v in values.items()})
    return table[0]


def test_flux_to_mag_uses_v35_zeropoint():
    # a flux of 1 e-/s gives the zero point itself
    mag, e_mag = gaia_photometry.flux_to_mag(1.0, 0.0, 'G')
    assert mag == pytest.approx(25.6273)
    # with no flux error, the error is the zero point error
    assert e_mag == pytest.approx(0.0015)


def test_v35_matches_archive_mag_with_esa_offsets():
    # archive magnitudes use the v3.4 zero points; ESA offsets to v3.5: G +0.0036, BP +0.0060, RP +0
    zp_v34 = {'G': 25.6237, 'BP': 25.3313, 'RP': 24.7747}
    offsets = {'G': 0.0036, 'BP': 0.0060, 'RP': 0.0}
    for band in zp_v34:
        archive_mag = -2.5 * np.log10(1234.5) + zp_v34[band]
        mag, _ = gaia_photometry.flux_to_mag(1234.5, 1.0, band)
        assert mag == pytest.approx(archive_mag + offsets[band], abs=1e-6)


def test_get_gaia_photometry(monkeypatch):
    row = _fake_row(source_id=1, phot_g_mean_flux=1e5, phot_g_mean_flux_error=10.,
                    phot_bp_mean_flux=5e4, phot_bp_mean_flux_error=20.,
                    phot_rp_mean_flux=np.nan, phot_rp_mean_flux_error=np.nan, dist=1.0 / 3600.)
    monkeypatch.setattr(gaia_photometry, 'query_nearest_source', lambda *args, **kwargs: row)

    phot = gaia_photometry.get_gaia_photometry(10., 20.)

    # RP has no valid flux and is skipped
    assert list(phot['band']) == ['GAIA4.G', 'GAIA4.BP']
    assert phot['meas'][0] == pytest.approx(-2.5 * np.log10(1e5) + 25.6273)
    assert phot['distance'][0] == pytest.approx(1.0)
    assert all(phot['unit'] == 'mag')


def test_get_gaia_photometry_no_source(monkeypatch):
    monkeypatch.setattr(gaia_photometry, 'query_nearest_source', lambda *args, **kwargs: None)
    assert len(gaia_photometry.get_gaia_photometry(10., 20.)) == 0


def test_drop_superseded_gaia():
    dtypes = gaia_photometry.PHOTOMETRY_DTYPES
    phot = np.array([('GAIA3E.G', 10.0, 0.01, 'mag', 1., '-'), ('2MASS.J', 9., 0.02, 'mag', 1., '-'),
                     ('GAIA4.G', 10.01, 0.002, 'mag', 1., '-')], dtype=dtypes)
    assert list(drop_superseded_gaia(phot)['band']) == ['2MASS.J', 'GAIA4.G']

    # without DR4, DR3 is kept
    assert list(drop_superseded_gaia(phot[:2])['band']) == ['GAIA3E.G', '2MASS.J']


def test_gaia4_filters_are_known():
    for band in ['GAIA4.G', 'GAIA4.BP', 'GAIA4.RP']:
        wave, trans = filters.get_response(band)
        assert len(wave) > 500
        assert 5000 < filters.eff_wave(band) < 8000

        # flux of a 0 magnitude star equals Flam0 = 10**(0.4 ZP) * conversion factor
        flux, _ = filters.mag2flux(0.0, 0.01, band)
        assert flux > 1e-9


def test_archive_maintenance_page_gives_clear_error(monkeypatch, capsys):
    class FakeJob:
        def get_results(self):
            print("<html><title>Archive down for maintenance</title></html>")
            raise ValueError("1:0: syntax error")

    class FakeGaia:
        @staticmethod
        def launch_job(query):
            return FakeJob()

    # archive.py imports the Gaia object at module level, so patch it there
    monkeypatch.setattr(archive, 'Gaia', FakeGaia)

    with pytest.raises(archive.GaiaArchiveUnavailable):
        archive.query_nearest_source(10., 20., ['source_id'])

    # the HTML of the maintenance page is not dumped on the terminal
    assert '<html>' not in capsys.readouterr().out
