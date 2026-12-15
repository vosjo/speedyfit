import numpy as np
import pytest

from speedyfit.gaia import xp_fit, xp_grid


def _observation(rng, n_bp=5, n_rp=6, scale=2.0):
    """A synthetic observation: obs = scale * model + correlated noise drawn from the covariance."""
    model = {'bp': rng.uniform(1, 10, n_bp), 'rp': rng.uniform(1, 10, n_rp)}
    cov = {}
    for band, n in (('bp', n_bp), ('rp', n_rp)):
        A = rng.normal(size=(n, n)) * 0.05
        cov[band] = A @ A.T + np.eye(n) * 0.01
    obs = {band: scale * model[band] + rng.multivariate_normal(np.zeros(len(model[band])), cov[band])
           for band in model}
    return xp_fit.XPObservation(obs['bp'], obs['rp'], cov['bp'], cov['rp']), model


def test_chi2_matches_explicit_formula():
    rng = np.random.default_rng(3)
    obs, model = _observation(rng)

    scale, chi2, _ = xp_fit.solve_scale(obs, model)

    expected = 0.0
    for band in ('bp', 'rp'):
        r = obs.coefficients[band] - scale * model[band]
        expected += r @ np.linalg.solve(obs.covariance[band], r)
    assert chi2 == pytest.approx(expected, rel=1e-10)

    # the scale is the least squares minimum: chi2 is higher on both sides
    for ds in (-1e-3, 1e-3):
        chi2_s = 0.0
        for band in ('bp', 'rp'):
            r = obs.coefficients[band] - (scale + ds) * model[band]
            chi2_s += r @ np.linalg.solve(obs.covariance[band], r)
        assert chi2_s > chi2


def test_scale_recovered_without_noise():
    rng = np.random.default_rng(4)
    obs, model = _observation(rng, scale=3.7)
    for band in ('bp', 'rp'):
        obs.coefficients[band] = 3.7 * model[band]

    scale, chi2, _ = xp_fit.solve_scale(obs, model, jitter=0.01,
                                        model_err={b: 0.01 * model[b] for b in model})
    assert scale == pytest.approx(3.7, rel=1e-10)
    assert chi2 == pytest.approx(0.0, abs=1e-12)


def test_jitter_and_model_errors_lower_chi2():
    rng = np.random.default_rng(5)
    obs, model = _observation(rng)
    model = {b: model[b] * 1.05 for b in model}  # a model that does not fit perfectly

    _, chi2_plain, _ = xp_fit.solve_scale(obs, model)
    _, chi2_jitter, _ = xp_fit.solve_scale(obs, model, jitter=0.02)
    _, chi2_both, _ = xp_fit.solve_scale(obs, model, jitter=0.02, model_err={b: 0.01 * model[b] for b in model})
    assert chi2_plain >= chi2_jitter >= chi2_both


def test_joint_scale_with_photometry():
    rng = np.random.default_rng(6)
    obs, model = _observation(rng, scale=2.0)
    syn = np.array([1.0, 2.0, 3.0])
    phot = (2.0 * syn, np.array([0.01, 0.01, 0.01]), syn)

    scale, chi2_xp, chi2_phot = xp_fit.solve_scale(obs, model, photometry=phot)
    # very precise photometry at scale 2 pulls the joint scale to 2
    assert scale == pytest.approx(2.0, rel=1e-3)
    assert chi2_phot >= 0 and chi2_xp >= 0


def test_observation_write_read(tmp_path):
    rng = np.random.default_rng(7)
    obs, _ = _observation(rng)
    obs.source_id = 891401431287038848
    filename = str(tmp_path / 'test.xp.fits')

    obs.write(filename)
    new = xp_fit.XPObservation.read(filename)

    assert new.source_id == obs.source_id
    for band in ('bp', 'rp'):
        assert np.array_equal(new.coefficients[band], obs.coefficients[band])
        assert np.array_equal(new.covariance[band], obs.covariance[band])


def test_rebin_flux_conserves_flux():
    wave = np.linspace(2900., 12100., 50000)  # AA, much finer than the 1 nm bins
    flux = 1 + np.sin(wave / 300.)
    grid = np.arange(300., 1200.5, 1.0)
    rebinned = xp_grid.rebin_flux(wave, flux, grid)

    inside = (wave >= 2995) & (wave <= 12005)
    assert np.sum(rebinned) * 10 == pytest.approx(np.trapezoid(flux[inside], wave[inside]), rel=1e-3)
    # a constant flux stays constant, also for a coarse model sampling
    coarse = np.arange(1000., 20000., 50.)
    assert np.allclose(xp_grid.rebin_flux(coarse, np.full(len(coarse), 3.0), grid), 3.0)


def test_interpolation_space_round_trip():
    rng = np.random.default_rng(8)
    bp, rp = rng.uniform(1, 10, (3, 5)), rng.uniform(1, 10, (3, 6))
    bp[:, 0], rp[:, 0] = 100., 200.
    bp_err, rp_err, Labs = 0.01 * bp, 0.01 * rp, np.array([1., 2., 3.])

    values = xp_grid._to_interpolation_space(bp, rp, bp_err, rp_err, Labs)
    for i in range(3):
        out = xp_grid._from_interpolation_space(values[i], 5, 6)
        for a, b in zip(out, (bp[i], rp[i], bp_err[i], rp_err[i], Labs[i])):
            assert np.allclose(a, b)


def _continuous_table(rng, n_bp=4, n_rp=5):
    """A one row continuous XP record in the GaiaXPy format, with a covariance matrix column."""
    import pandas as pd
    row = {'source_id': [123]}
    for band, n in (('bp', n_bp), ('rp', n_rp)):
        A = rng.normal(size=(n, n))
        corr = np.corrcoef(A @ A.T + np.eye(n))
        err = rng.uniform(1, 2, n)
        std = 1.5
        row[f'{band}_n_parameters'] = [n]
        row[f'{band}_coefficients'] = [rng.uniform(10, 20, n)]
        row[f'{band}_standard_deviation'] = [std]
        row[f'{band}_coefficient_errors'] = [err]
        row[f'{band}_coefficient_correlations'] = [corr]
        row[f'{band}_covariance_matrix'] = [np.outer(err, err) * corr / std ** 2]
    return pd.DataFrame(row)


def test_observation_from_continuous_keeps_record(tmp_path):
    rng = np.random.default_rng(9)
    table = _continuous_table(rng)

    obs = xp_fit.XPObservation.from_continuous(table, meta={'inputcor': True})
    assert obs.source_id == 123
    assert obs.meta == {'inputcor': True, 'release': 'DR4'}
    assert np.array_equal(obs.covariance['bp'], table['bp_covariance_matrix'][0])

    filename = str(tmp_path / 'record.xp.fits')
    obs.write(filename)
    new = xp_fit.XPObservation.read(filename)
    assert new.meta == {'release': 'DR4', 'inputcor': True}

    # the continuous record can be rebuilt for gaiaxpy
    rebuilt = new.to_continuous()
    for band in ('bp', 'rp'):
        for key in ('coefficients', 'coefficient_errors', 'coefficient_correlations'):
            assert np.allclose(rebuilt[f'{band}_{key}'][0], table[f'{band}_{key}'][0])
        assert rebuilt[f'{band}_standard_deviation'][0] == pytest.approx(1.5)
        assert rebuilt[f'{band}_n_parameters'][0] == table[f'{band}_n_parameters'][0]


def test_to_continuous_needs_record():
    rng = np.random.default_rng(10)
    obs, _ = _observation(rng)
    with pytest.raises(ValueError):
        obs.to_continuous()
