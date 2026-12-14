import numpy as np
import pytest

from speedyfit.main import apply_error_floor, validate_setup


def test_apply_error_floor():
    bands = np.array(['GAIA4.G', '2MASS.J'])
    flux = np.array([1.0, 2.0])
    err = np.array([0.001, 0.2])  # about 0.001 mag and 0.11 mag

    new_err = apply_error_floor(bands, flux, err, 0.01)

    # the precise band is raised to 0.01 mag, the other one is unchanged
    assert new_err[0] == pytest.approx(1.0 * np.log(10) / 2.5 * 0.01)
    assert new_err[1] == pytest.approx(0.2)


@pytest.mark.parametrize('floor', [None, 0])
def test_no_error_floor(floor):
    err = np.array([0.001, 0.2])
    assert np.array_equal(apply_error_floor(np.array(['A.B', 'C.D']), np.array([1., 2.]), err, floor), err)


def _setup(tmp_path, **extra):
    phot = tmp_path / 'test.phot'
    phot.write_text('')
    setup = dict(photometryfile=str(phot), photband_index='band', obs_index='flux', err_index='eflux',
                 pnames=['teff'], limits=[[5000, 6000]], constraints={}, derived_limits={})
    setup.update(extra)
    return setup


def test_validate_error_floor(tmp_path):
    assert validate_setup(_setup(tmp_path, error_floor=0.01))
    assert validate_setup(_setup(tmp_path))
    with pytest.raises(AssertionError):
        validate_setup(_setup(tmp_path, error_floor=-0.01))
    with pytest.raises(AssertionError):
        validate_setup(_setup(tmp_path, error_floor='0.01'))
