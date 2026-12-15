"""
Model grids in Gaia DR4 BP/RP (XP) coefficient space.

Every model of a raw atmosphere grid is reddened and projected onto the Gaia DR4 XP instrument model with
gaiaxpy.simulate. The resulting BP and RP coefficients can be compared directly with the observed XP coefficients,
using their full covariance (Montegriffo et al. 2026, arXiv:2612.03817).

The coefficient grid has the same rows (teff, logg, ebv) and Labs as the integrated photometry grid, so that both can
be used in the same fit. It is stored next to the integrated grid in SPEEDYFIT_MODELS as
xp<grid>_law<law>_Rv<Rv>.fits

Columns:
    teff, logg, ebv, Labs
    bp_0 ... bp_<n-1>, rp_0 ... rp_<m-1>                  coefficients of the model surface flux
    bp_err_0 ..., rp_err_0 ...                             instrument model uncertainty of the coefficients

The coefficients are linear in the input flux, so they scale with (R/d)**2 like the integrated fluxes.
"""
import os
import time

import numpy as np

from astropy.io import fits
from astropy.table import Table

from speedyfit import reddening, model, interpol

# The gaiaxpy simulator rebins the input onto 310-1000 nm (BP) and 580-1200 nm (RP) in 1 nm steps.
SIM_SAMPLING = np.arange(300., 1200.5, 1.0)  # nm

# Model fluxes at the stellar surface are huge in W/m2/nm. They are scaled down before simulating, and the
# coefficients are scaled back, which is allowed because the simulated coefficients are linear in the input flux.
SIM_FLUX_SCALE = 1e-20

ERG_S_CM2_AA_TO_W_M2_NM = 1e-2


def rebin_flux(wave, flux, grid_nm):
    """
    Flux conserving rebinning of a model spectrum onto 1 nm bins centred on grid_nm.

    Works for models sampled more finely (e.g. TMAP) and more coarsely (e.g. Kurucz) than the bins.

    :param wave: model wavelengths in AA, increasing
    :param flux: model flux per AA
    :param grid_nm: bin centres in nm, equally spaced
    :return: mean flux in every bin, per AA
    """
    wave = np.asarray(wave, dtype=float)
    flux = np.asarray(flux, dtype=float)
    step = (grid_nm[1] - grid_nm[0]) * 10.
    edges = np.concatenate([[grid_nm[0] * 10 - step / 2], grid_nm * 10 + step / 2])

    # cumulative integral of the flux, interpolated at the bin edges
    cumulative = np.concatenate([[0.], np.cumsum(0.5 * (flux[1:] + flux[:-1]) * np.diff(wave))])
    integral = np.interp(edges, wave, cumulative)
    return np.diff(integral) / step


def coefficient_columns(n_bp, n_rp):
    bp = [f'bp_{i}' for i in range(n_bp)]
    rp = [f'rp_{i}' for i in range(n_rp)]
    return bp, rp, [f'bp_err_{i}' for i in range(n_bp)], [f'rp_err_{i}' for i in range(n_rp)]


def simulate_coefficients(fluxes):
    """
    Project model spectra onto the Gaia DR4 XP instrument model.

    :param fluxes: 2D array (n_spectra, len(SIM_SAMPLING)) with flux in erg/s/cm2/AA on SIM_SAMPLING
    :return: bp, rp, bp_err, rp_err as 2D arrays (n_spectra, n_coefficients)
    """
    import pandas as pd
    from gaiaxpy import simulate

    sim_flux = [f * ERG_S_CM2_AA_TO_W_M2_NM * SIM_FLUX_SCALE for f in fluxes]
    table = pd.DataFrame({'source_id': np.arange(len(sim_flux)), 'flux': sim_flux})
    out, _ = simulate(table, sampling=SIM_SAMPLING, save_file=False, disable_info=True, release='dr4')

    def stack(column):
        return np.vstack([np.asarray(c, dtype=float) for c in out[column]]) / SIM_FLUX_SCALE

    return stack('bp_coefficients'), stack('rp_coefficients'), \
        stack('bp_coefficient_errors'), stack('rp_coefficient_errors')


def xp_grid_filename(integrated_file):
    """xp<grid>... file name that belongs to an integrated grid file i<grid>..."""
    directory, name = os.path.split(integrated_file)
    if not name.startswith('i'):
        raise ValueError(f"Not an integrated grid file name: {name}")
    return os.path.join(directory, 'xp' + name[1:])


def build_xp_grid(integrated_file, raw_file, outfile=None, batch_size=500, teffrange=None, loggrange=None,
                  ebvrange=None):
    """
    Build the XP coefficient grid that belongs to an integrated photometry grid.

    The rows (teff, logg, ebv), Labs, reddening law and Rv are taken from the integrated grid. Each row is reddened
    from the matching raw model and projected onto the XP instrument model.

    :param integrated_file: integrated grid (i<grid>_law..._Rv....fits)
    :param raw_file: raw model grid it was computed from
    :param outfile: output file, default xp<grid>_law..._Rv....fits next to the integrated grid
    :param batch_size: number of spectra per gaiaxpy.simulate call (each call has ~15 s overhead)
    :param teffrange, loggrange, ebvrange: optional (min, max) to build only part of the grid, e.g. for testing
    :return: path of the written grid
    """
    outfile = outfile or xp_grid_filename(integrated_file)

    table = Table.read(integrated_file, hdu=1)
    law = table.meta.get('REDLAW', 'fitzpatrick2004')
    Rv = float(table.meta.get('RV', 3.1))

    keep = np.ones(len(table), bool)
    for name, rng in (('teff', teffrange), ('logg', loggrange), ('ebv', ebvrange)):
        if rng is not None:
            keep &= (table[name] >= rng[0]) & (table[name] <= rng[1])
    table = table[keep]['teff', 'logg', 'ebv', 'Labs']
    print(f"{os.path.basename(integrated_file)}: {len(table)} rows, law={law}, Rv={Rv}")

    with fits.open(raw_file) as raw:
        models = {(float(h.header['TEFF']), float(h.header['LOGG'])): i for i, h in enumerate(raw[1:], start=1)}
        keys = np.array(list(models.keys()))

        # reddened model fluxes on the simulator sampling, one row per grid row
        fluxes = np.full((len(table), len(SIM_SAMPLING)), np.nan)
        for teff, logg in np.unique(np.vstack([table['teff'], table['logg']]).T, axis=0):
            match = np.where(np.isclose(keys[:, 0], teff, rtol=1e-6) & np.isclose(keys[:, 1], logg, rtol=1e-6))[0]
            if len(match) == 0:
                print(f"No raw model for teff={teff}, logg={logg}: these rows are set to NaN")
                continue
            hdu = raw[models[tuple(keys[match[0]])]]
            wave, flux = hdu.data['wavelength'], hdu.data['flux']

            for j in np.where((table['teff'] == teff) & (table['logg'] == logg))[0]:
                flux_ = reddening.redden(flux, wave=wave, ebv=table['ebv'][j], rtype='flux', law=law, Rv=Rv)
                fluxes[j] = rebin_flux(wave, flux_, SIM_SAMPLING)

    valid = np.all(np.isfinite(fluxes), axis=1)
    results = None
    c0 = time.time()
    index = np.where(valid)[0]
    for start in range(0, len(index), batch_size):
        rows = index[start:start + batch_size]
        bp, rp, bp_err, rp_err = simulate_coefficients(fluxes[rows])
        if results is None:
            results = [np.full((len(table), a.shape[1]), np.nan) for a in (bp, rp, bp_err, rp_err)]
        for res, a in zip(results, (bp, rp, bp_err, rp_err)):
            res[rows] = a
        done = start + len(rows)
        print(f"  {done}/{len(index)} spectra, about {(time.time() - c0) / done * (len(index) - done):.0f} s remaining")

    n_bp, n_rp = results[0].shape[1], results[1].shape[1]
    names = coefficient_columns(n_bp, n_rp)
    for cols, values in zip(names, results):
        for i, col in enumerate(cols):
            table[col] = values[:, i]

    table.meta['GRIDFILE'] = os.path.basename(raw_file)
    table.meta['INTFILE'] = os.path.basename(integrated_file)
    table.meta['REDLAW'] = law
    table.meta['RV'] = Rv
    table.meta['XPREL'] = 'DR4'
    table.meta['N_BP'] = n_bp
    table.meta['N_RP'] = n_rp
    try:
        import gaiaxpy
        table.meta['GAIAXPY'] = gaiaxpy.__version__
    except Exception:
        pass

    table.write(outfile, format='fits', overwrite=True)
    print(f"Written XP coefficient grid to {outfile}")
    return outfile


# ---------------------------------------------------------------------------------------------------------------------
# Loading and interpolating the grid

def _to_interpolation_space(bp, rp, bp_err, rp_err, Labs):
    """
    Coefficients are interpolated as log10 of the first coefficient and the other coefficients relative to it, so that
    the strong dependence of the flux level on teff is interpolated in log, like the integrated photometry.
    """
    bp0, rp0 = bp[:, :1], rp[:, :1]
    return np.hstack([np.log10(bp0), bp[:, 1:] / bp0, bp_err / bp0,
                      np.log10(rp0), rp[:, 1:] / rp0, rp_err / rp0,
                      np.log10(Labs)[:, None]])


def _from_interpolation_space(values, n_bp, n_rp):
    i = 0
    bp0 = 10 ** values[i]; i += 1
    bp = np.concatenate([[bp0], values[i:i + n_bp - 1] * bp0]); i += n_bp - 1
    bp_err = values[i:i + n_bp] * bp0; i += n_bp
    rp0 = 10 ** values[i]; i += 1
    rp = np.concatenate([[rp0], values[i:i + n_rp - 1] * rp0]); i += n_rp - 1
    rp_err = values[i:i + n_rp] * rp0; i += n_rp
    Labs = 10 ** values[i]
    return bp, rp, bp_err, rp_err, Labs


class XPGrid:
    """
    An XP coefficient grid cut to the requested parameter ranges and prepared for linear interpolation.
    """

    def __init__(self, gridfile, teffrange=(-np.inf, np.inf), loggrange=(-np.inf, np.inf),
                 ebvrange=(-np.inf, np.inf)):
        table = Table.read(gridfile, hdu=1)
        self.n_bp, self.n_rp = int(table.meta['N_BP']), int(table.meta['N_RP'])
        bp_cols, rp_cols, bp_err_cols, rp_err_cols = coefficient_columns(self.n_bp, self.n_rp)

        keep = np.ones(len(table), bool)
        for name, (low, high) in (('teff', teffrange), ('logg', loggrange), ('ebv', ebvrange)):
            values = np.asarray(table[name])
            # extend the range to the nearest grid points outside it, so that interpolation at the limits works
            below, above = values[values <= low], values[values >= high]
            low = below.max() if len(below) else values.min()
            high = above.min() if len(above) else values.max()
            keep &= (values >= low) & (values <= high)
        table = table[keep]

        def array(cols):
            return np.vstack([np.asarray(table[c], dtype=float) for c in cols]).T

        data = _to_interpolation_space(array(bp_cols), array(rp_cols), array(bp_err_cols), array(rp_err_cols),
                                       np.asarray(table['Labs'], dtype=float))
        pars = np.vstack([np.asarray(table[n], dtype=float) for n in ('teff', 'logg', 'ebv')])
        self.axis_values, self.pixelgrid = interpol.create_pixeltypegrid(pars, data.T)

    def __call__(self, teff, logg, ebv):
        """
        Interpolated model at the stellar surface.

        :return: bp, rp, bp_err, rp_err (coefficients and instrument model errors), Labs, or None when the
                 parameters are outside the grid
        """
        for value, axis in zip((teff, logg, ebv), self.axis_values):
            if not axis[0] <= value <= axis[-1]:
                return None
        p = np.array([[teff], [logg], [ebv]], dtype=float)
        values = interpol.interpolate(p, self.axis_values, self.pixelgrid)[:, 0]
        return _from_interpolation_space(values, self.n_bp, self.n_rp)


def get_xp_grid_file(gridname):
    """Path of the XP coefficient grid that belongs to a grid name from grid_description.yaml."""
    return xp_grid_filename(model.get_grid_file(integrated=True, grid=gridname))
