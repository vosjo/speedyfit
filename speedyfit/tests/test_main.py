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


def test_add_xp_plots_to_setup_templates():
    import yaml
    from speedyfit.main import add_xp_plots
    from speedyfit.default_setup import default_single, default_binary

    for template in (default_single, default_binary):
        text = template.replace('<objectname>', 'BD+34 1543')
        new = add_xp_plots(text, 'BD+34 1543', 'binary')
        # the template placeholders are not valid yaml, so only check the added lines
        lines = new.splitlines()
        assert 'plot3:' in lines and 'plot4:' in lines
        assert ' type: xp_fit' in lines and ' type: sed_xp_fit' in lines
        assert ' path: BD+34 1543_xp_binary.png' in lines
        assert ' path: BD+34 1543_sed_xp_binary.png' in lines
        assert new.startswith(text.rstrip('\n'))

    # numbering continues after the highest existing plot, and the result is valid yaml
    text = "objectname: x\nplot1:\n type: sed_fit\nplot5:\n type: distribution\n"
    setup = yaml.safe_load(add_xp_plots(text, 'x', 'kurucz'))
    assert setup['plot6'] == {'type': 'xp_fit', 'path': 'x_xp_kurucz.png'}
    assert setup['plot7'] == {'type': 'sed_xp_fit', 'path': 'x_sed_xp_kurucz.png'}
