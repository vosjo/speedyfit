"""
Plot of a Gaia XP spectrum fit: the observed and model spectra, and the residuals.

The fit itself is done in coefficient space. For the plot, the observed and the model coefficients are converted to
sampled spectra with gaiaxpy.calibrate, using the same basis, so that the comparison is shown as it is fitted.
"""
import numpy as np
import pylab as pl

from .xp_fit import XPObservation, BANDS
from .xp_download import sampled_spectrum


def model_observation(xp_likelihood, pars, scale):
    """The model coefficients for pars, multiplied by scale, as an XPObservation with the record of the observation."""
    obs = xp_likelihood.observation
    model, _ = xp_likelihood.model(pars)
    if model is None:
        raise ValueError("The model can not be computed for these parameters (outside the grid?)")
    return XPObservation(scale * model['bp'], scale * model['rp'], obs.covariance['bp'], obs.covariance['rp'],
                         source_id=obs.source_id, record=obs.record, meta=obs.meta, solution_id=obs.solution_id)


def plot_xp_fit(xp_likelihood, pars, scale):
    """
    Plot the observed XP spectrum with the model for the given parameters and scale, and the residuals in units of
    the observed errors.

    :param xp_likelihood: XPLikelihood used in the fit
    :param pars: dict with the model parameters (teff, logg, ebv, rad, ... as in the results)
    :param scale: scale factor 1/d**2 (d in Rsol)
    """
    obs_spec = sampled_spectrum(xp_likelihood.observation)
    mod_spec = sampled_spectrum(model_observation(xp_likelihood, pars, scale))

    wave, flux, eflux = obs_spec['wave'], obs_spec['flux'], obs_spec['eflux']
    model_flux = mod_spec['flux']

    ax1 = pl.axes([0.10, 0.35, 0.85, 0.58])
    ax1.fill_between(wave, flux - eflux, flux + eflux, color='C0', alpha=0.3, lw=0)
    ax1.plot(wave, flux, color='C0', lw=1, label='Gaia XP')
    ax1.plot(wave, model_flux, color='C3', lw=1, label='model')
    ax1.set_ylabel('Flux [erg/s/cm$^2$/$\\AA$]')
    ax1.tick_params(labelbottom=False)
    ax1.legend()

    chi2 = pars.get('chi2_xp', np.nan)
    n = sum(len(xp_likelihood.observation.coefficients[b]) for b in BANDS)
    ax1.set_title('XP fit: $\\chi^2$ = {:.1f} for {} coefficients (jitter {:.1%}, weight {})'.format(
        chi2, n, xp_likelihood.jitter, xp_likelihood.weight), fontsize=10)

    ax2 = pl.axes([0.10, 0.10, 0.85, 0.23], sharex=ax1)
    ax2.plot(wave, (flux - model_flux) / eflux, color='k', lw=1)
    ax2.axhline(0, color='C3', ls='--')
    ax2.set_xlabel('Wavelength [$\\AA$]')
    ax2.set_ylabel('(O-C) / $\\sigma$')
    ax2.set_xlim(wave[0], wave[-1])

    return ax1, ax2


def plot_sed_xp_fit(obs, obs_err, photbands, xp_likelihood, pars, gridnames, plot_components=True):
    """
    Plot the photometry and the Gaia XP spectrum together with the model SED, and the residuals of both in
    magnitudes.

    Top panel: model SED (closest grid model, reddened and scaled), the observed and model XP spectra, the fitted
    photometry and the model photometry (crosses). For binaries the two components are shown as dashed lines.
    Bottom panel: (O-C) in magnitudes for the photometry (points) and the XP spectrum (line, with the 1 sigma band of
    the observed spectrum).

    :param obs, obs_err, photbands: the photometry used in the fit (absolute fluxes)
    :param xp_likelihood: XPLikelihood used in the fit
    :param pars: dict with the model parameters and 'scale' (best or percentile values from the results)
    :param gridnames: names of the model grids (as in the setup), one per component
    """
    import matplotlib.cm as cm

    from speedyfit import model, filters, reddening

    pars = dict(pars)
    scale = pars['scale']

    # -- XP spectra
    obs_spec = sampled_spectrum(xp_likelihood.observation)
    mod_spec = sampled_spectrum(model_observation(xp_likelihood, pars, scale))
    xw, xf, xe, xm = obs_spec['wave'], obs_spec['flux'], obs_spec['eflux'], mod_spec['flux']

    # -- model photometry and model SED
    model_pars = {k: v for k, v in pars.items() if k != 'd'}
    waves = np.array([filters.eff_wave(p) for p in photbands])
    if len(photbands):
        syn, _ = model.get_itable(grid=gridnames, photbands=photbands, **{k: [v] for k, v in model_pars.items()})
        syn = np.asarray(syn).reshape(-1)
    else:
        syn = np.array([])

    wave, flux = model.get_table(grid=gridnames, **model_pars)
    flux = reddening.redden(flux, wave=wave, ebv=pars['ebv'], rtype='flux', law='fitzpatrick2004')

    components = []
    if plot_components and 'teff2' in pars:
        for i, color in ((0, 'g'), (1, 'b')):
            ind = '' if i == 0 else '2'
            w_, f_ = model.get_table(grid=gridnames[i], teff=pars['teff' + ind], logg=pars['logg' + ind],
                                     rad=pars['rad' + ind], ebv=pars['ebv'])
            f_ = reddening.redden(f_, wave=w_, ebv=pars['ebv'], rtype='flux', law='fitzpatrick2004')
            components.append((w_, f_, color))

    # -- axis limits covering the photometry and the spectrum
    all_waves = np.concatenate([waves, [xw[0], xw[-1]]])
    xlim = (0.9 * np.min(all_waves), 1.1 * np.max(all_waves))
    all_flux = np.concatenate([obs, xf[xf > 0]])
    ylim = (0.7 * np.min(all_flux), 1.5 * np.max(all_flux))

    # -- top panel
    ax1 = pl.axes([0.10, 0.36, 0.85, 0.56])
    in_range = (wave >= xlim[0]) & (wave <= xlim[1])
    ax1.plot(wave[in_range], scale * flux[in_range], '-', color='0.5', lw=0.8, label='model SED')
    for w_, f_, color in components:
        sel = (w_ >= xlim[0]) & (w_ <= xlim[1])
        ax1.plot(w_[sel], scale * f_[sel], '--', color=color, lw=0.8)

    ax1.fill_between(xw, xf - xe, xf + xe, color='C0', alpha=0.3, lw=0)
    ax1.plot(xw, xf, '-', color='C0', lw=1.2, label='Gaia XP')
    ax1.plot(xw, xm, '-', color='C3', lw=1.0, label='model XP')

    systems = np.array([p.split('.')[0] for p in photbands])
    colors = dict(zip(sorted(set(systems)), cm.viridis(np.linspace(0, 0.85, max(len(set(systems)), 1)))))
    for system in sorted(set(systems)):
        s = systems == system
        ax1.errorbar(waves[s], obs[s], yerr=obs_err[s], ls='', marker='o', ms=5, color=colors[system], label=system)
    if len(syn):
        ax1.plot(waves, scale * syn, 'x', color='C3', ms=7)

    ax1.set_xscale('log')
    ax1.set_yscale('log')
    ax1.set_xlim(xlim)
    ax1.set_ylim(ylim)
    ax1.set_ylabel('Flux [erg/s/cm$^2$/$\\AA$]')
    ax1.tick_params(labelbottom=False)
    ax1.legend(loc='upper right', prop={'size': 9}, numpoints=1)

    # band names on top
    ax_top = ax1.twiny()
    ax_top.set_xscale('log')
    ax_top.set_xlim(xlim)
    ax_top.set_xticks(waves)
    ax_top.set_xticklabels([b.split('.')[-1] for b in photbands], fontsize=8)
    ax_top.minorticks_off()

    chi2_xp, chi2_phot = pars.get('chi2_xp', np.nan), pars.get('chi2_phot', np.nan)
    n_xp = sum(len(xp_likelihood.observation.coefficients[b]) for b in BANDS)
    pl.figtext(0.10, 0.965, '$\\chi^2_{{XP}}$ = {:.1f} ({} coefficients)    $\\chi^2_{{phot}}$ = {:.1f} ({} bands)'.format(
        chi2_xp, n_xp, chi2_phot, len(photbands)), fontsize=10)

    # -- residuals in magnitudes
    ax2 = pl.axes([0.10, 0.10, 0.85, 0.24], sharex=ax1)
    good = (xf > 0) & (xm > 0)
    xp_oc = -2.5 * np.log10(xf[good] / xm[good])
    xp_err = 2.5 / np.log(10) * xe[good] / xf[good]
    ax2.fill_between(xw[good], -xp_oc - xp_err, -xp_oc + xp_err, color='C0', alpha=0.3, lw=0)
    ax2.plot(xw[good], -xp_oc, '-', color='C0', lw=1)

    if len(syn):
        oc = 2.5 * np.log10(obs / (scale * syn))
        e_oc = 2.5 / np.log(10) * obs_err / obs
        for system in sorted(set(systems)):
            s = systems == system
            ax2.errorbar(waves[s], oc[s], yerr=e_oc[s], ls='', marker='o', ms=5, color=colors[system])

    ax2.axhline(0, color='k', ls='--', lw=0.8)
    ax2.set_xscale('log')
    ax2.set_xlim(xlim)
    ax2.set_xlabel('Wavelength [$\\AA$]')
    ax2.set_ylabel('(O-C) [mag]')

    return ax1, ax2
