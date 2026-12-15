import numpy as np
import pandas as pd
import pytest

from speedyfit.gaia import xp_download


def test_get_gaia_spectrum_converts_units(monkeypatch):
    sampling = np.array([336., 338., 340.])
    spectra = pd.DataFrame({'source_id': [123], 'flux': [np.array([1e-14, 2e-14, 3e-14])],
                            'flux_error': [np.array([1e-15, 1e-15, 1e-15])]})

    def fake_calibrate(ids, **kwargs):
        assert ids == [123]
        assert kwargs['release'] == 'dr4'
        return spectra, sampling

    # xp_download imports calibrate from gaiaxpy at module level, so patch it there
    monkeypatch.setattr(xp_download, 'calibrate', fake_calibrate)

    table = xp_download.get_gaia_spectrum(123)

    # nm -> AA, and W/m2/nm -> erg/s/cm2/AA
    assert table['wave'] == pytest.approx([3360., 3380., 3400.])
    assert table['flux'] == pytest.approx([1e-12, 2e-12, 3e-12])
    assert table['eflux'] == pytest.approx([1e-13] * 3)


def test_default_release_is_dr4():
    import inspect
    assert inspect.signature(xp_download.get_gaia_spectrum).parameters['release'].default == 'dr4'
    assert inspect.signature(xp_download.get_spectrum).parameters['release'].default == 'dr4'
    assert inspect.signature(xp_download.find_gaia_source).parameters['release'].default == 'dr4'


def test_unknown_release():
    with pytest.raises(ValueError):
        xp_download.get_gaia_spectrum(123, release='dr5')


def test_write_read_spectrum(tmp_path, monkeypatch):
    from astropy.table import Table

    table = Table([[3360., 3380.], [1e-12, 2e-12], [1e-13, 1e-13]], names=['wave', 'flux', 'eflux'])
    filename = str(tmp_path / 'test.spec')

    xp_download.write_spectrum(table, filename)
    wave, flux, eflux = xp_download.read_spectrum(filename)

    assert wave == pytest.approx([3360., 3380.])
    assert flux == pytest.approx([1e-12, 2e-12])
    assert eflux == pytest.approx([1e-13, 1e-13])
