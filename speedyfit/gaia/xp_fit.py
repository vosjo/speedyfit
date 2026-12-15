"""
Chi-square of Gaia DR4 XP spectra in coefficient space.

The observed BP and RP coefficients are compared with model coefficients (see xp_grid) using the full covariance of
the observed coefficients. In coefficient space this covariance can be inverted, which is not the case for the sampled
spectra (Montegriffo et al. 2026, arXiv:2612.03817).

The total covariance per band is

    C = C_obs + diag(e_model**2) + diag((jitter * m)**2)

with e_model the instrument model uncertainty of the model coefficients (from gaiaxpy.simulate) and jitter an optional
relative systematic error on the model coefficients, which plays the role of the error floor of the photometry.

The model coefficients scale linearly with (R/d)**2. The scale factor is solved analytically (weighted least squares),
on the XP spectrum alone or together with the photometry.
"""
import numpy as np

from astropy.io import fits

BANDS = ('bp', 'rp')


class XPObservation:
    """
    Observed XP coefficients and their covariance matrices.

    Besides the coefficients and covariance, the continuous spectrum record of the archive (coefficient errors,
    correlations, standard deviation, number of parameters) is kept when available, so that the original record can be
    rebuilt, e.g. to create the sampled spectrum with gaiaxpy.calibrate without downloading it again.

    :param bp, rp: coefficient vectors
    :param cov_bp, cov_rp: covariance matrices of the coefficients
    :param source_id: Gaia source id
    :param record: optional dict per band with 'coefficient_errors', 'coefficient_correlations',
                   'standard_deviation' and 'n_parameters'
    :param meta: optional dict with extra information, written to the FITS header (e.g. release, input_correction)
    """

    RECORD_ARRAYS = ('coefficient_errors', 'coefficient_correlations')
    RECORD_VALUES = ('standard_deviation', 'n_parameters')

    def __init__(self, bp, rp, cov_bp, cov_rp, source_id=None, record=None, meta=None, solution_id=None):
        self.coefficients = {'bp': np.asarray(bp, dtype=float), 'rp': np.asarray(rp, dtype=float)}
        self.covariance = {'bp': np.asarray(cov_bp, dtype=float), 'rp': np.asarray(cov_rp, dtype=float)}
        self.source_id = source_id
        self.solution_id = solution_id  # Gaia archive solution id, identifies the data release for GaiaXPy
        self.record = record or {}
        self.meta = meta or {}
        for band in BANDS:
            n = len(self.coefficients[band])
            if self.covariance[band].shape != (n, n):
                raise ValueError(f"{band} covariance has shape {self.covariance[band].shape}, expected {(n, n)}")

    @classmethod
    def from_continuous(cls, table, release='dr4', meta=None):
        """
        Create the observation from one row of continuous XP spectra, as read by GaiaXPy from the Gaia archive or
        returned by gaiaxpy.simulate.

        The covariance computed by GaiaXPy (<band>_covariance_matrix) is used when present. Otherwise it is
        reconstructed with gaiaxpy from the errors and correlations, C^-1 = W^T W with W the inverse square root
        covariance, so that the GaiaXPy scaling conventions are applied in both cases.
        """
        table = table.iloc[[0]].reset_index(drop=True)
        coefficients, covariance, record = {}, {}, {}
        for band in BANDS:
            coefficients[band] = np.asarray(table[f'{band}_coefficients'][0], dtype=float)

            if f'{band}_covariance_matrix' in table:
                covariance[band] = np.asarray(table[f'{band}_covariance_matrix'][0], dtype=float)
            else:
                from gaiaxpy import get_inverse_square_root_covariance_matrix
                W = get_inverse_square_root_covariance_matrix(table, band=band, release=release)
                if W is None:
                    raise ValueError(f"No valid {band.upper()} covariance for this source.")
                covariance[band] = np.linalg.inv(W.T @ W)

            record[band] = {}
            for key in cls.RECORD_ARRAYS + cls.RECORD_VALUES:
                if f'{band}_{key}' in table:
                    record[band][key] = np.asarray(table[f'{band}_{key}'][0])

        source_id = int(table['source_id'][0]) if 'source_id' in table else None
        solution_id = int(table['solution_id'][0]) if 'solution_id' in table else None
        meta = dict(meta or {})
        meta.setdefault('release', release.upper())
        return cls(coefficients['bp'], coefficients['rp'], covariance['bp'], covariance['rp'], source_id=source_id,
                   record=record, meta=meta, solution_id=solution_id)

    def write(self, filename):
        """Write the coefficients, covariances and the continuous record to a FITS file."""
        primary = fits.PrimaryHDU()
        primary.header['SOURCEID'] = (-1 if self.source_id is None else self.source_id, 'Gaia source id')
        if self.solution_id is not None:
            primary.header['SOLUTID'] = (int(self.solution_id), 'Gaia archive solution id')
        for key, value in self.meta.items():
            primary.header[key.upper()[:8]] = value
        hdus = [primary]
        for band in BANDS:
            hdus.append(fits.ImageHDU(self.coefficients[band], name=f'{band}_coefficients'))
            hdus.append(fits.ImageHDU(self.covariance[band], name=f'{band}_covariance'))
            for key in self.RECORD_ARRAYS:
                if key in self.record.get(band, {}):
                    hdus.append(fits.ImageHDU(np.asarray(self.record[band][key], dtype=float),
                                              name=f'{band}_{key}'))
            for key, short in zip(self.RECORD_VALUES, ('STDDEV', 'NPARAM')):
                if key in self.record.get(band, {}):
                    primary.header[f'{band.upper()}{short}'] = self.record[band][key].item()
        fits.HDUList(hdus).writeto(filename, overwrite=True)

    @classmethod
    def read(cls, filename):
        with fits.open(filename) as hdus:
            header = hdus[0].header
            source_id = header.get('SOURCEID', -1)
            solution_id = header.get('SOLUTID', None)
            names = [h.name.lower() for h in hdus]
            data, record = {}, {}
            for band in BANDS:
                data[band] = (hdus[f'{band}_coefficients'].data.astype(float),
                              hdus[f'{band}_covariance'].data.astype(float))
                record[band] = {key: hdus[f'{band}_{key}'].data.astype(float)
                                for key in cls.RECORD_ARRAYS if f'{band}_{key}' in names}
                for key, short in zip(cls.RECORD_VALUES, ('STDDEV', 'NPARAM')):
                    if f'{band.upper()}{short}' in header:
                        record[band][key] = np.asarray(header[f'{band.upper()}{short}'])
            meta = {k.lower(): header[k] for k in ('RELEASE', 'INPUTCOR') if k in header}
        return cls(data['bp'][0], data['rp'][0], data['bp'][1], data['rp'][1],
                   source_id=None if source_id == -1 else int(source_id), record=record, meta=meta,
                   solution_id=None if solution_id is None else int(solution_id))

    def to_continuous(self):
        """
        Rebuild the continuous spectrum record as a one row pandas DataFrame in the GaiaXPy format, e.g. as input for
        gaiaxpy.calibrate. Requires the record (errors, correlations, standard deviation, n_parameters).
        """
        import pandas as pd

        row = {'source_id': [self.source_id]}
        if self.solution_id is not None:
            row['solution_id'] = [self.solution_id]
        for band in BANDS:
            row[f'{band}_coefficients'] = [self.coefficients[band]]
            for key in self.RECORD_ARRAYS + self.RECORD_VALUES:
                if key not in self.record.get(band, {}):
                    raise ValueError(f"The {band} {key} is not available, the continuous record can not be rebuilt.")
                value = self.record[band][key]
                row[f'{band}_{key}'] = [value if np.ndim(value) else value.item()]
        return pd.DataFrame(row)


def _total_covariance(obs, band, model, model_err, scale, jitter):
    cov = obs.covariance[band].copy()
    extra = np.zeros(len(model))
    if model_err is not None:
        extra += (scale * np.asarray(model_err)) ** 2
    if jitter:
        extra += (jitter * scale * np.asarray(model)) ** 2
    cov[np.diag_indices_from(cov)] += extra
    return cov


def _whitened(obs, model, model_err, scale, jitter):
    """
    Whitened observation and model per band: with C = L L^T, return L^-1 o and L^-1 m, so that
    chi2(s) = |L^-1 o - s L^-1 m|^2.
    """
    out = {}
    for band in BANDS:
        cov = _total_covariance(obs, band, model[band], None if model_err is None else model_err[band], scale, jitter)
        L = np.linalg.cholesky(cov)
        out[band] = (np.linalg.solve(L, obs.coefficients[band]), np.linalg.solve(L, model[band]))
    return out


def xp_normal_terms(obs, model, model_err=None, scale=1.0, jitter=0.0):
    """
    Terms of chi2(s) = oo - 2 s mo + s**2 mm for the XP spectrum, with the covariance evaluated at the given scale.

    :param obs: XPObservation
    :param model: dict with 'bp' and 'rp' model coefficients at scale 1
    :param model_err: dict with the instrument model errors at scale 1, or None
    :param scale: scale used to evaluate the model dependent part of the covariance
    :param jitter: relative systematic error on the model coefficients
    :return: oo, mo, mm
    """
    oo = mo = mm = 0.0
    for o, m in _whitened(obs, model, model_err, scale, jitter).values():
        oo += o @ o
        mo += m @ o
        mm += m @ m
    return oo, mo, mm


def photometry_normal_terms(obs, obs_err, syn):
    """Terms of chi2(s) = oo - 2 s mo + s**2 mm for absolute fluxes with independent errors."""
    obs, syn = np.asarray(obs, dtype=float), np.asarray(syn, dtype=float)
    w = 1.0 / np.asarray(obs_err, dtype=float) ** 2
    return np.sum(w * obs ** 2), np.sum(w * syn * obs), np.sum(w * syn ** 2)


def solve_scale(obs, model, model_err=None, jitter=0.0, photometry=None, weight=1.0, iterations=2):
    """
    Least squares scale factor (R/d)**2 and chi2 of the XP spectrum, optionally together with photometry.

    The model part of the covariance depends on the scale, so the scale is solved iteratively, starting from the
    solution with the observed covariance only.

    :param obs: XPObservation
    :param model: dict with 'bp' and 'rp' model coefficients at scale 1
    :param model_err: dict with instrument model errors at scale 1, or None
    :param jitter: relative systematic error on the model coefficients
    :param photometry: optional (obs, obs_err, syn) arrays of absolute fluxes, fitted with the same scale
    :param weight: weight of the XP spectrum: the scale minimises weight * chi2_xp + chi2_photometry
    :return: scale, chi2_xp, chi2_photometry (chi2_xp without the weight applied)
    """
    phot_terms = photometry_normal_terms(*photometry) if photometry is not None else (0.0, 0.0, 0.0)

    # first solve with the observed covariance only, then include the model errors and jitter at the current scale
    oo, mo, mm = xp_normal_terms(obs, model)
    scale = (weight * mo + phot_terms[1]) / (weight * mm + phot_terms[2])
    for i in range(iterations):
        oo, mo, mm = xp_normal_terms(obs, model, model_err, scale, jitter)
        scale = (weight * mo + phot_terms[1]) / (weight * mm + phot_terms[2])

    # chi2 from the residuals, with the covariance evaluated at the final scale (computing it from the normal terms
    # would lose precision by cancellation when the fit is good)
    chi2_xp = 0.0
    for o, m in _whitened(obs, model, model_err, scale, jitter).values():
        r = o - scale * m
        chi2_xp += r @ r
    chi2_phot = 0.0
    if photometry is not None:
        p_obs, p_err, p_syn = (np.asarray(a, dtype=float) for a in photometry)
        chi2_phot = np.sum(((p_obs - scale * p_syn) / p_err) ** 2)
    return scale, chi2_xp, chi2_phot


# ---------------------------------------------------------------------------------------------------------------------
# Selection of the photometry that is fitted together with the XP spectrum

# XP spectra cover 336-1020 nm in the sampled DR4 spectra
XP_WAVE_RANGE = (3360., 10200.)  # AA


def overlap_fraction(photband, wave_range=XP_WAVE_RANGE):
    """
    Fraction of the response of a pass band that falls inside the XP wavelength range.

    The response is weighted with the wavelength, as for photon counting detectors (see filters.synthetic_flux).
    """
    from speedyfit import filters

    wave, trans = filters.get_response(photband)
    wave, trans = np.asarray(wave, dtype=float), np.asarray(trans, dtype=float)
    weight = np.clip(trans, 0, None) * wave
    inside = (wave >= wave_range[0]) & (wave <= wave_range[1])
    total = np.trapezoid(weight, wave)
    if total <= 0:
        return 0.0
    return float(np.trapezoid(np.where(inside, weight, 0.0), wave) / total)


def _is_gaia(photband):
    return photband.split('.')[0].upper().startswith('GAIA')


def select_photometry_for_xp(photbands, max_overlap=0.5, include=None, verbose=True):
    """
    Select the photometry that is fitted together with an XP spectrum.

    - Gaia BP and RP (of any Gaia release) are always removed: they are integrated XP spectra, the same photons.
    - Gaia G is kept: it is measured with the astrometric field CCDs, independently of the XP spectra.
    - Other bands with more than max_overlap of their response inside the XP wavelength range are removed, unless they
      are named in include (band name like 'APASS.V' or system name like 'APASS', as in photband_include).

    :param photbands: array of band names
    :param max_overlap: maximum fraction of the response inside the XP range for a band to be kept
    :param include: list of bands or systems that are always kept (except Gaia BP and RP)
    :return: boolean array, True for the bands to keep
    """
    include = include or []
    keep = np.ones(len(photbands), bool)
    removed = []
    for i, band in enumerate(photbands):
        system, name = band.split('.', 1)
        if _is_gaia(band):
            if name.upper() in ('BP', 'RP'):
                keep[i] = False
                removed.append(f"{band} (same photons as the XP spectrum)")
            continue
        if band in include or system in include:
            continue
        fraction = overlap_fraction(band)
        if fraction > max_overlap:
            keep[i] = False
            removed.append(f"{band} ({fraction:.0%} inside the XP range)")

    if verbose and removed:
        print("Photometry not used together with the XP spectrum:")
        for r in removed:
            print(f"\t {r}")
    return keep


# ---------------------------------------------------------------------------------------------------------------------
# Model and likelihood


def _component_pars(pars, index):
    """teff, logg, ebv and rad of component index ('' for the first, '2' for the second) from the fit parameters."""
    teff = pars['teff' + index]
    if 'logg' + index in pars:
        logg = pars['logg' + index]
    elif 'g' + index in pars:
        logg = np.log10(pars['g' + index])
    else:
        raise KeyError(f"No logg{index} or g{index} in the parameters")
    ebv = pars['ebv' + index] if 'ebv' + index in pars else pars['ebv']
    rad = pars.get('rad' + index, 1.0)
    return teff, logg, ebv, rad


class XPModel:
    """
    Model XP coefficients of a single star or a binary, at the distance of the stellar surface: the coefficients of
    each component are multiplied by its radius squared (rad, rad2 in Rsol) and summed, so that the model only
    needs to be multiplied by the scale 1/d**2 (d in Rsol), like the integrated photometry in model.get_itable.

    :param grids: list of XPGrid, one per component
    """

    def __init__(self, grids):
        self.grids = list(grids)

    def __call__(self, pars):
        """
        :return: model coefficients {'bp', 'rp'} and instrument model errors {'bp', 'rp'}, or (None, None) if the
                 parameters are outside the grid
        """
        model = {'bp': 0.0, 'rp': 0.0}
        variance = {'bp': 0.0, 'rp': 0.0}
        for i, grid in enumerate(self.grids):
            teff, logg, ebv, rad = _component_pars(pars, '' if i == 0 else str(i + 1))
            values = grid(teff, logg, ebv)
            if values is None:
                return None, None
            bp, rp, bp_err, rp_err, _ = values
            for band, c, e in (('bp', bp, bp_err), ('rp', rp, rp_err)):
                model[band] = model[band] + rad ** 2 * c
                variance[band] = variance[band] + (rad ** 2 * e) ** 2

        if not all(np.all(np.isfinite(model[b])) for b in BANDS):
            return None, None
        return model, {b: np.sqrt(variance[b]) for b in BANDS}


class XPLikelihood:
    """
    Data chi2 of an XP spectrum together with photometry, with one common scale factor.

        chi2 = weight * chi2_xp + chi2_photometry

    :param observation: XPObservation
    :param model: XPModel
    :param jitter: relative systematic error on the model coefficients (default 1%)
    :param weight: weight of the XP spectrum relative to the photometry
    """

    def __init__(self, observation, model, jitter=0.01, weight=1.0):
        self.observation = observation
        self.model = model
        self.jitter = jitter
        self.weight = weight

    @property
    def n_coefficients(self):
        return sum(len(self.observation.coefficients[b]) for b in BANDS)

    def __call__(self, pars, photometry=None):
        """
        :param pars: fit parameters (teff, logg or g, ebv, rad and teff2, ... for a binary)
        :param photometry: optional (obs, obs_err, syn) arrays of absolute fluxes, syn as returned by model.get_itable
        :return: chi2, scale, chi2_xp, chi2_photometry. chi2 is inf when the model can not be computed.
        """
        model, model_err = self.model(pars)
        if model is None:
            return np.inf, np.nan, np.inf, np.inf

        if photometry is not None and len(photometry[0]) == 0:
            photometry = None
        try:
            scale, chi2_xp, chi2_phot = solve_scale(self.observation, model, model_err=model_err, jitter=self.jitter,
                                                    photometry=photometry, weight=self.weight)
        except np.linalg.LinAlgError:
            return np.inf, np.nan, np.inf, np.inf

        if not np.isfinite(scale) or scale <= 0:
            return np.inf, np.nan, np.inf, np.inf

        return self.weight * chi2_xp + chi2_phot, scale, chi2_xp, chi2_phot
