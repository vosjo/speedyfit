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

    table['solution_id'] = [4545785689505005568]
    obs = xp_fit.XPObservation.from_continuous(table, meta={'inputcor': True})
    assert obs.source_id == 123
    assert obs.solution_id == 4545785689505005568
    assert obs.meta == {'inputcor': True, 'release': 'DR4'}
    assert np.array_equal(obs.covariance['bp'], table['bp_covariance_matrix'][0])

    filename = str(tmp_path / 'record.xp.fits')
    obs.write(filename)
    new = xp_fit.XPObservation.read(filename)
    assert new.meta == {'release': 'DR4', 'inputcor': True}

    # the continuous record can be rebuilt for gaiaxpy
    assert new.solution_id == 4545785689505005568
    rebuilt = new.to_continuous()
    assert rebuilt['solution_id'][0] == 4545785689505005568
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


# ---------------------------------------------------------------------------------------------------------------------
# Photometry selection, model and likelihood

def test_overlap_fraction():
    # fully inside the XP range, fully outside, and a band at the red edge
    assert xp_fit.overlap_fraction('APASS.V') > 0.95
    assert xp_fit.overlap_fraction('2MASS.J') == pytest.approx(0.0)
    assert xp_fit.overlap_fraction('WISE.W1') == pytest.approx(0.0)
    assert xp_fit.overlap_fraction('GALEX.NUV') == pytest.approx(0.0)


def test_select_photometry_for_xp():
    bands = np.array(['GAIA4.G', 'GAIA4.BP', 'GAIA4.RP', 'GAIA3E.BP', 'APASS.V', 'APASS.B', '2MASS.J', 'WISE.W1',
                      'GALEX.NUV'])
    keep = xp_fit.select_photometry_for_xp(bands, verbose=False)
    assert list(bands[keep]) == ['GAIA4.G', '2MASS.J', 'WISE.W1', 'GALEX.NUV']

    # bands or systems in photband_include are kept, Gaia BP/RP never
    keep = xp_fit.select_photometry_for_xp(bands, include=['APASS.V', 'GAIA4'], verbose=False)
    assert list(bands[keep]) == ['GAIA4.G', 'APASS.V', '2MASS.J', 'WISE.W1', 'GALEX.NUV']

    # with max_overlap=1 only Gaia BP and RP are removed
    keep = xp_fit.select_photometry_for_xp(bands, max_overlap=1.0, verbose=False)
    assert 'APASS.V' in bands[keep] and 'GAIA4.BP' not in bands[keep]


def _fake_xp_grid(filename, n_bp=4, n_rp=5):
    """A small XP grid where the coefficients depend linearly on teff, logg and ebv."""
    from astropy.table import Table
    rows = [(t, g, e) for t in (5000., 6000., 7000.) for g in (4.0, 5.0) for e in (0.0, 0.1)]
    table = Table(rows=rows, names=['teff', 'logg', 'ebv'])
    table['Labs'] = table['teff'] / 1000.
    for band, n in (('bp', n_bp), ('rp', n_rp)):
        for i in range(n):
            # first coefficient large and positive, the others small
            table[f'{band}_{i}'] = (100. + table['teff'] / 100.) if i == 0 else \
                (table['teff'] / 1000. + i * table['logg'] - 10 * table['ebv'])
            table[f'{band}_err_{i}'] = 0.001 * table[f'{band}_0']
    table.meta.update({'N_BP': n_bp, 'N_RP': n_rp})
    table.write(filename, format='fits', overwrite=True)
    return filename


def test_xp_grid_interpolation(tmp_path):
    grid = xp_grid.XPGrid(_fake_xp_grid(str(tmp_path / 'xp.fits')))
    bp, rp, bp_err, rp_err, Labs = grid(5500., 4.5, 0.05)
    # the first coefficient is interpolated in log, so not exactly linear: close to the linear value
    assert bp[0] == pytest.approx(155., rel=1e-3)
    assert Labs == pytest.approx(5.5, rel=1e-2)
    # coefficients relative to the first one are interpolated linearly
    assert len(bp) == 4 and len(rp) == 5 and np.all(bp_err > 0)


def test_xp_model_binary_is_sum_of_components(tmp_path):
    grid = xp_grid.XPGrid(_fake_xp_grid(str(tmp_path / 'xp.fits')))
    single = xp_fit.XPModel([grid])
    binary = xp_fit.XPModel([grid, grid])

    p1 = dict(teff=5500., logg=4.5, ebv=0.05, rad=2.0)
    p2 = dict(teff=6500., logg=4.5, ebv=0.05, rad=0.5)
    m1, e1 = single(p1)
    m2, e2 = single(p2)
    mb, eb = binary(dict(teff=5500., logg=4.5, rad=2.0, teff2=6500., logg2=4.5, rad2=0.5, ebv=0.05))

    for band in ('bp', 'rp'):
        assert np.allclose(mb[band], m1[band] + m2[band])
        assert np.allclose(eb[band], np.sqrt(e1[band] ** 2 + e2[band] ** 2))

    # g instead of logg (used for binaries with a mass ratio constraint)
    mg, _ = single(dict(teff=5500., g=10 ** 4.5, ebv=0.05, rad=2.0))
    assert np.allclose(mg['bp'], m1['bp'])

    # outside the grid
    assert single(dict(teff=9000., logg=4.5, ebv=0.05, rad=1.0)) == (None, None)


def test_xp_likelihood_weight(tmp_path):
    grid = xp_grid.XPGrid(_fake_xp_grid(str(tmp_path / 'xp.fits')))
    model = xp_fit.XPModel([grid])
    pars = dict(teff=6000., logg=4.0, ebv=0.0, rad=1.0)
    m, _ = model(pars)

    # observation 5% off the model, photometry exactly at scale 2
    rng = np.random.default_rng(11)
    obs = xp_fit.XPObservation(2.1 * m['bp'], 2.1 * m['rp'], np.eye(4) * 0.01, np.eye(5) * 0.01)
    syn = np.array([1., 2.])
    phot = (2.0 * syn, np.array([0.02, 0.02]), syn)

    full = xp_fit.XPLikelihood(obs, model, jitter=0.0, weight=1.0)
    low = xp_fit.XPLikelihood(obs, model, jitter=0.0, weight=1e-6)
    chi2_f, scale_f, chi2_xp_f, chi2_p_f = full(pars, photometry=phot)
    chi2_l, scale_l, chi2_xp_l, chi2_p_l = low(pars, photometry=phot)

    # the XP spectrum pulls the scale towards 2.1, with a tiny weight the photometry decides (scale 2)
    assert 2.09 < scale_f <= 2.1
    assert scale_l == pytest.approx(2.0, rel=1e-3)
    assert chi2_f == pytest.approx(chi2_xp_f + chi2_p_f)
    assert chi2_l == pytest.approx(1e-6 * chi2_xp_l + chi2_p_l)

    # without photometry
    chi2, scale, chi2_xp, chi2_p = full(pars)
    assert scale == pytest.approx(2.1) and chi2_p == 0.0
