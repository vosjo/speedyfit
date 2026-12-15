import os

import yaml
import argparse
import numpy as np
import pylab as pl
import corner

from astropy.io import ascii

from numpy.lib.recfunctions import append_fields, repack_fields

from speedyfit import mcmc, model, plotting, fileio, filters, photometry_query
from speedyfit.gaia import xp_download, xp_fit, xp_grid
from speedyfit.default_setup import default_binary, default_single


def select_photometry(photbands, obs, obs_err, remove_nan=True, remove_color=True, include=None, exclude=None,
                      verbose=True):
    """
    Function to select the wanted photometry.

    - removes photometry with nan values in value or error
    - removed colors
    - selects photometry based on include and exclude arrays
    """

    # -- remove photometry with nan values in measurement or error.
    if remove_nan:
        nani = np.isnan(obs) | np.isnan(obs_err)
        if any(nani) and verbose:
            print("Warning: there are NaN values in the following photometric bands:")
            for p in photbands[nani]:
                print("\t {}".format(p))
            print("They were removed")
        obs, obs_err, photbands = obs[~nani], obs_err[~nani], photbands[~nani]

    # -- remove colors
    if remove_color:
        color = np.array([filters.is_color(p) for p in photbands])
        s = np.where(~color)
        if any(color) and verbose:
            print("Warning: The following colors were removed:")
            for p in photbands[s]:
                print("\t {}".format(p))
        photbands, obs, obs_err = photbands[s], obs[s], obs_err[s]

    # -- only include bands that are requested based on the include keyword, or exclude all non wanted photometry
    #    based on the exclude keyword.
    if include is not None:
        photsys_include = [x for x in include if not '.' in x]
        photband_include = [x for x in include if '.' in x]
        incband = []
        for i, photband in enumerate(photbands):
            if photband in photband_include or photband.split('.')[0] in photsys_include:
                incband.append(i)
        incband = (np.array(incband),)
        photbands, obs, obs_err = photbands[incband], obs[incband], obs_err[incband]

    elif exclude is not None:
        photsys_exclude = [x for x in exclude if not '.' in x]
        photband_exclude = [x for x in exclude if '.' in x]
        incband = []
        for i, photband in enumerate(photbands):
            if photband not in photband_exclude and photband.split('.')[0] not in photsys_exclude:
                incband.append(i)
        incband = (np.array(incband),)
        photbands, obs, obs_err = photbands[incband], obs[incband], obs_err[incband]

    return photbands, obs, obs_err


def apply_error_floor(photbands, obs, obs_err, error_floor, verbose=True):
    """
    Raise the flux errors to a minimum relative error.

    The floor is given in magnitudes and converted to a relative flux error: e_flux >= flux * ln(10) / 2.5 * floor.
    This guards against bands with very small errors (e.g. Gaia DR4, ~0.002 mag) dominating the fit, when the
    model systematics are larger than the measurement errors.

    :param photbands: array of band names
    :param obs: array of fluxes
    :param obs_err: array of flux errors
    :param error_floor: minimum error in magnitudes. 0 or None means no floor.
    :return: array of flux errors with the floor applied
    """
    if not error_floor:
        return obs_err

    min_err = np.abs(obs) * np.log(10) / 2.5 * error_floor
    raised = obs_err < min_err

    if verbose and any(raised):
        print(f"Error floor of {error_floor} mag applied to: {', '.join(photbands[raised])}")

    return np.where(raised, min_err, obs_err)


def get_observations(setup):
    # -- parse photometry
    if isinstance(setup['photband_index'], str):
        data = ascii.read(setup['photometryfile'], format='fixed_width')
        photbands = np.array(data['band'])
        obs = np.array(data['flux'])
        obs_err = np.array(data['eflux'])
    else:
        data = ascii.read(setup['photometryfile'], data_start=0, header_start=None)

        setup['photband_index'] = data.colnames[setup['photband_index']]
        setup['obs_index'] = data.colnames[setup['obs_index']]
        setup['err_index'] = data.colnames[setup['err_index']]

        photbands = np.array(data[setup['photband_index']])
        obs = np.array(data[setup['obs_index']])
        obs_err = np.array(data[setup['err_index']])

    # -- select the requested photometry
    photbands, obs, obs_err = select_photometry(photbands, obs, obs_err, remove_nan=True, remove_color=True,
                                                include=setup.get('photband_include', None),
                                                exclude=setup.get('photband_exclude', None))

    # -- apply a minimum error, to avoid very precise bands dominating the fit
    obs_err = apply_error_floor(photbands, obs, obs_err, setup.get('error_floor', None))

    return photbands, obs, obs_err


def get_xp_observation(setup, photbands, obs, obs_err):
    """
    Read the Gaia XP spectrum given by the xpfile option, and select the photometry that is fitted together with it
    (see gaia.xp_fit.select_photometry_for_xp).

    :return: XPObservation or None, and the selected photbands, obs, obs_err
    """
    if not setup.get('xpfile', None):
        return None, photbands, obs, obs_err

    observation = xp_fit.XPObservation.read(setup['xpfile'])
    print(f"Fitting the Gaia {observation.meta.get('release', '')} XP spectrum of source {observation.source_id} "
          f"from {setup['xpfile']} together with the photometry")

    keep = xp_fit.select_photometry_for_xp(photbands, max_overlap=setup.get('xp_photband_overlap', 0.5),
                                           include=setup.get('photband_include', None))
    return observation, photbands[keep], obs[keep], obs_err[keep]


def build_xp_likelihood(setup, observation):
    """
    Load the XP coefficient grids for the parameter limits in the setup and create the XP likelihood.

    Has to be called before fit_sed, which converts logg to g in the setup for binaries with a mass ratio constraint.
    """
    pnames = list(setup['pnames'])
    limits = np.array(setup['limits'], dtype=float)

    grids = []
    for i, gridname in enumerate(setup['grids']):
        ind = '' if i == 0 else str(i + 1)
        gridfile = xp_grid.get_xp_grid_file(gridname)
        if not os.path.isfile(gridfile):
            raise FileNotFoundError(f"The XP coefficient grid for grid '{gridname}' does not exist: {gridfile}. "
                                    f"Create it with the make_xp_grids.py command.")
        grids.append(xp_grid.XPGrid(gridfile,
                                    teffrange=limits[pnames.index('teff' + ind)],
                                    loggrange=limits[pnames.index('logg' + ind)],
                                    ebvrange=limits[pnames.index('ebv')]))

    return xp_fit.XPLikelihood(observation, xp_fit.XPModel(grids),
                               jitter=setup.get('xp_jitter', 0.01), weight=setup.get('xp_weight', 1.0))


def validate_setup(setup):

    # check the photometry file
    assert 'photometryfile' in setup, "You need to provide a photometry file in the setup using the photometryfile" \
                                      " argument. This can be a n absolute or relative path."
    assert os.path.isfile(setup['photometryfile']), f"The photometry file: {setup['photometryfile']} does not exist."

    assert 'photband_index' in setup, "You need to set the photband_index in your setup."
    assert 'obs_index' in setup, "You need to set the obs_index in your setup."
    assert 'err_index' in setup, "You need to set the err_index in your setup."

    # check the error floor
    floor = setup.get('error_floor', None)
    assert floor is None or (isinstance(floor, (int, float)) and floor >= 0), \
        f"error_floor needs to be a number >= 0 (minimum error in magnitudes), received: {floor}"

    # check the XP spectrum options
    if setup.get('xpfile', None):
        assert os.path.isfile(setup['xpfile']), f"The XP spectrum file: {setup['xpfile']} does not exist."
    jitter = setup.get('xp_jitter', 0.01)
    assert isinstance(jitter, (int, float)) and jitter >= 0, f"xp_jitter needs to be a number >= 0, received: {jitter}"
    weight = setup.get('xp_weight', 1.0)
    assert isinstance(weight, (int, float)) and weight > 0, f"xp_weight needs to be a number > 0, received: {weight}"
    overlap = setup.get('xp_photband_overlap', 0.5)
    assert isinstance(overlap, (int, float)) and 0 <= overlap <= 1, \
        f"xp_photband_overlap needs to be a number between 0 and 1, received: {overlap}"

    # check if the number of parameters and limits match up.
    assert len(setup['pnames']) == len(setup['limits']), \
        f"The number of parameters fitted has to match the provided limits. Received: \n{len(setup['pnames'])} " \
        f"pnames: {setup['pnames']} \n and \n{len(setup['limits'])} limits: {setup['limits']}"

    # check constraints
    assert type(setup['constraints']) is dict, "Constraints need to be provided as a dictionary in the setup."
    for i, (con, val) in enumerate(list(setup['constraints'].items())):
        assert len(val) == 2 or len(val) == 3, f"Constraint {i}: {con} = {val} can not be parsed. Constraints need " \
                                 f"to have the form of: parameter: [val, error] or parameter: [val, -error, +error]"

    # check derived limits
    assert type(setup['derived_limits']) is dict, "Derived limits need to be provided as a dictionary in the setup."

    return True


def fit_sed(setup, photbands, obs, obs_err, xp_likelihood=None):

    # -- pars limits
    pnames = setup['pnames']
    limits = np.array(setup['limits'])

    # -- pars constraints
    constraints = setup['constraints']
    for con, val in list(constraints.items()):
        if len(val) == 2:
            constraints[con] = [val[0], val[1], val[1]]

    if 'parallax' in constraints:
        p, pm, pp = constraints.pop('parallax')
        constraints['distance'] = [1000. / p, 1000. * pm / p ** 2, 1000. * pp / p ** 2]

    print("Applied constraints: ")
    for con, val in list(constraints.items()):
        print("\t {} = {} - {} + {}".format(con, val[0], val[1], val[2]))

    if 'distance' in constraints:
        # convert pc to Rsol
        constraints['distance'] = [44365810.04823812 * constraints['distance'][0],
                                   44365810.04823812 * constraints['distance'][1],
                                   44365810.04823812 * constraints['distance'][2], ]

    # -- pars limits on derived properties
    derived_limits = setup['derived_limits']

    # -- pars grid
    gridnames = setup['grids']
    grids = model.load_grids(gridnames, pnames, limits, photbands)

    # -- switch logg to g for a binary system
    if 'q' in constraints:
        if 'logg' in pnames:
            limits[pnames.index('logg')] = 10 ** limits[pnames.index('logg')]
            pnames[pnames.index('logg')] = 'g'

        if 'logg2' in pnames:
            limits[pnames.index('logg2')] = 10 ** limits[pnames.index('logg2')]
            pnames[pnames.index('logg2')] = 'g2'

        if 'logg' in constraints:
            g = 10 ** constraints['logg'][0]
            g_el = g * constraints['logg'][1] * np.log(10)
            g_eu = g * constraints['logg'][2] * np.log(10)
            constraints['g'] = [g, g_el, g_eu]

        if 'logg2' in constraints:
            g = 10 ** constraints['logg2'][0]
            g_el = g * constraints['logg2'][1] * np.log(10)
            g_eu = g * constraints['logg2'][2] * np.log(10)
            constraints['g2'] = [g, g_el, g_eu]

    # -- check for variables that are kept fixed
    fixed = np.where(limits[:, 0] == limits[:, 1])
    varied = np.where(limits[:, 0] != limits[:, 1])

    pnames = np.array(pnames)
    fixed_variables = {}
    for par, val in zip(pnames[fixed], limits[:, 0][fixed]):
        fixed_variables[par] = val

    pnames = list(pnames[varied])
    limits = limits[varied]

    # -- pars mcmc setup
    nwalkers = setup.get('nwalkers', 100)
    nsteps = setup.get('nsteps', 2000)
    nrelax = setup.get('nrelax', 500)
    a = setup.get('a', 10)

    # -- MCMC
    results, samples = mcmc.MCMC(obs, obs_err, photbands,
                                 pnames, limits, grids,
                                 fixed_variables=fixed_variables,
                                 constraints=constraints, derived_limits=derived_limits,
                                 nwalkers=nwalkers, nsteps=nsteps, nrelax=nrelax,
                                 a=a, xp_likelihood=xp_likelihood)

    # -- add fixed variables to results dictionary
    for par, val in list(fixed_variables.items()):
        results[par] = [val, val, 0, 0]

    # -- deal with the switch back to logg
    if 'g' in samples.dtype.names:
        samples = append_fields(samples, 'logg', np.log10(samples['g']), usemask=False)

    if 'g' in results:
        results['logg'] = np.log10(results['g'])
        results.pop('g')

    if 'g2' in samples.dtype.names:
        samples = append_fields(samples, 'logg2', np.log10(samples['g2']), usemask=False)

    if 'g2' in results:
        results['logg2'] = np.log10(results['g2'])
        results.pop('g2')

    _ = constraints.pop('g', None)
    _ = constraints.pop('g2', None)

    names = list(samples.dtype.names)
    if 'g' in names: names.remove('g')
    if 'g2' in names: names.remove('g2')
    samples = samples[names]

    percentiles = setup.get('percentiles', [16, 50, 84])
    pc = np.percentile(samples.view(np.float64).reshape(samples.shape + (-1,)), percentiles, axis=0)
    pars = {}
    for p, v, e1, e2 in zip(samples.dtype.names, pc[1], pc[1] - pc[0], pc[2] - pc[1]):
        results[p] = [results[p], v, e1, e2]
        pars[p] = v

    return results, samples, constraints, gridnames


def write_results(setup, results, samples, obs, obs_err, photbands):

    outpars, outvals = [], []
    for par in ['teff', 'logg', 'L', 'rad']:
        outpars.append(par)
        outpars.append(par + '_err')
        outvals.append(results[par][1])
        outvals.append(np.average([results[par][2], results[par][3]]))

    if 'teff2' in results:
        for par in ['teff2', 'logg2', 'L2', 'rad2']:
            outpars.append(par)
            outpars.append(par + '_err')
            outvals.append(results[par][1])
            outvals.append(np.average([results[par][2], results[par][3]]))

    resultfile = setup.get('resultfile', None)
    if resultfile is not None:
        import pandas as pd
        data = pd.DataFrame(data=[outvals], columns=outpars)
        data.to_csv(resultfile, index=False)

    datafile = setup.get('datafile', None)
    if not datafile is None:
        fileio.write2fits(samples, datafile, setup=setup)

    h5file = setup.get('h5file', None)
    if h5file is not None:
        fileio.write_summary2hdf5(setup['objectname'], samples, obs, obs_err, photbands, pars=results,
                                  grids=setup['grids'], filename=h5file)


def plot_results(setup, results, samples, constraints, gridnames, obs, obs_err, photbands, xp_likelihood=None):

    # check for 10 possible plots. Should be enough for now.
    for i in range(10):

        pindex = 'plot' + str(i)
        if not pindex in setup: continue

        if setup[pindex]['type'] == 'sed_fit':

            res = setup[pindex].get('result', 'best')

            pl.figure(i)
            pl.clf()
            pl.subplots_adjust(wspace=0.25)
            plotting.plot_fit(obs, obs_err, photbands, pars=results, constraints=constraints, grids=setup['grids'],
                              gridnames=gridnames, result=res)

            if not setup[pindex].get('path', None) is None:
                pl.savefig(setup[pindex].get('path', 'sed_fit.png'))

        if setup[pindex]['type'] == 'xp_fit':
            if xp_likelihood is None:
                print(f"{pindex}: an xp_fit plot needs an XP spectrum (xpfile option), skipped.")
                continue

            from speedyfit.gaia import xp_plot

            index = 1 if setup[pindex].get('result', 'best') == 'pc' else 0
            pars = {p: v[index] for p, v in results.items()}

            pl.figure(i, figsize=(10, 6))
            pl.clf()
            xp_plot.plot_xp_fit(xp_likelihood, pars, pars['scale'])

            if not setup[pindex].get('path', None) is None:
                pl.savefig(setup[pindex].get('path', 'xp_fit.png'))

        if setup[pindex]['type'] == 'sed_xp_fit':
            if xp_likelihood is None:
                print(f"{pindex}: a sed_xp_fit plot needs an XP spectrum (xpfile option), skipped.")
                continue

            from speedyfit.gaia import xp_plot

            index = 1 if setup[pindex].get('result', 'best') == 'pc' else 0
            pars = {p: v[index] for p, v in results.items()}

            pl.figure(i, figsize=(10, 7))
            pl.clf()
            xp_plot.plot_sed_xp_fit(obs, obs_err, photbands, xp_likelihood, pars, gridnames)

            if not setup[pindex].get('path', None) is None:
                pl.savefig(setup[pindex].get('path', 'sed_xp_fit.png'))

        if setup[pindex]['type'] == 'constraints':

            pl.figure(i, figsize=(2 * len(constraints), 6))
            pl.clf()
            pl.subplots_adjust(wspace=0.40, left=0.07, right=0.98)

            plotting.plot_constraints(constraints, samples, results)

            if not setup[pindex].get('path', None) is None:
                pl.savefig(setup[pindex].get('path', 'constraints.png'))

        if setup[pindex]['type'] == 'distribution':

            pars1 = []
            for p in setup[pindex].get('parameters', ['teff', 'rad', 'L', 'd']):
                if p in samples.dtype.names: pars1.append(p)

            data = repack_fields(samples[pars1])

            if setup[pindex].get('show_best', False):
                truths = [results[p][0] for p in data.dtype.names]
            else:
                truths = None

            fig = corner.corner(data.view(np.float64).reshape(data.shape + (-1,)),
                                labels=data.dtype.names,
                                quantiles=setup[pindex].get('quantiles', [0.16, 0.5, 0.84]),
                                levels=setup[pindex].get('levels', [0.393, 0.865, 0.95]),
                                truths=truths,
                                show_titles=True, title_kwargs={"fontsize": 12}, )

            if not setup[pindex].get('path', None) is None:
                pl.savefig(setup[pindex].get('path', 'distribution.png'))


# ====================================================================================================================
# Command line stuff below.

def create_setup(args):
    object_name = args. object_name
    grid  = args.grid
    parallax = args.parallax
    photometry = args.photometry
    spectra = args.spectra

    filename = "{}_setup_{}.yaml".format(object_name, grid)

    # excluded photometry
    if grid == 'munari':
        photband_exclude = "['GALEX', 'SDSS', 'WISE']"
    else:
        photband_exclude = "['GALEX', 'SKYMAPPER', 'SDSS', 'WISE.W3', 'WISE.W4']"

    # parameter ranges
    if grid != 'binary':
        ranges = model.get_grid_ranges(grid=grid)
        ranges['ebv'] = (0, 0.10)

        parameter_limits = ""
        for par in ['teff', 'logg', 'rad', 'ebv']:
            parameter_limits += "\n- [{}, {}]".format(ranges[par][0], ranges[par][1])
    else:
        parameter_limits = "- [3500, 10000] \n- [4.31, 4.31] \n- [0.01, 2.5] \n"\
                     "- [20000, 50000] \n- [5.8, 5.8] \n- [0.01, 0.5] \n- [0, 0.10]"

    # constraints
    constraints = "{}"
    if parallax:
        plx, e_plx = photometry_query.get_parallax(object_name)
        if plx is not None and e_plx is not None:
            constraints = "\n  parallax: [{:0.4f}, {:0.4f}]".format(plx, e_plx)


    # grids
    if grid == 'binary':
        model_grids = "- kurucz\n- tmap"
    else:
        model_grids = "- {}".format(grid)

    out = default_single if grid != 'binary' else default_binary
    out = out.replace('<objectname>', object_name)
    out = out.replace('<photfilename>', object_name + '.phot')
    out = out.replace('<photband_exclude>', photband_exclude)
    out = out.replace('<parameter_limits>', parameter_limits)
    out = out.replace('<constraints>', constraints)
    out = out.replace('<model_grids>', model_grids)
    out = out.replace('<postfix>', grid)
    if spectra:
        out = out.replace('# xpfile:', 'xpfile:')
        out = add_xp_plots(out, object_name, grid)

    ofile = open(filename, 'w')
    ofile.write(out)
    ofile.close()

    if photometry:
        photometry = photometry_query.get_photometry(object_name, filename=object_name + '.phot')

    if spectra:
        download_spectrum(object_name, filename=object_name + '.xp.fits')

    print(f"To start the fit run:\n\tspeedyfit fit {filename}")


def add_xp_plots(setup_text, object_name, postfix):
    """
    Add the xp_fit and sed_xp_fit plots to the text of a setup file, numbered after the plots that are already in it.
    """
    import re

    numbers = [int(n) for n in re.findall(r'^plot(\d+):', setup_text, flags=re.MULTILINE)]
    n = max(numbers, default=0)

    plots = ''
    for i, (ptype, name) in enumerate((('xp_fit', 'xp'), ('sed_xp_fit', 'sed_xp')), start=n + 1):
        plots += f"plot{i}:\n type: {ptype}\n path: {object_name}_{name}_{postfix}.png\n"

    return setup_text.rstrip('\n') + '\n' + plots


def download_spectrum(object_name, filename, source_id=None):
    """
    Download the Gaia XP coefficients and covariance. A failure is reported but does not stop the command, so the
    photometry is kept.
    """
    try:
        return xp_download.get_spectrum(object_name, filename=filename, source_id=source_id)
    except Exception as e:
        print(f"Could not download the Gaia XP spectrum ({type(e).__name__}): {str(e).strip().splitlines()[0][:300]}")
        print("The Gaia archive may be temporarily unavailable, try again later.")
        return None


def get_photometry(args):
    object_name = args.object_name
    outputfile = args.output_file

    if outputfile is None:
        outputfile = object_name + '.phot'

    photometry = photometry_query.get_photometry(object_name, filename=outputfile)

    if args.spectra or args.plot_spectra:
        basename = os.path.splitext(outputfile)[0]
        observation = download_spectrum(object_name, filename=basename + '.xp.fits', source_id=args.gaia_id)

        if observation is not None and args.plot_spectra:
            # the sampled spectrum is computed locally from the downloaded coefficients
            specfile = basename + '.spec'
            xp_download.write_spectrum(xp_download.sampled_spectrum(observation), specfile)
            show_spectrum(specfile, outputfile)


def show_spectrum(specfile, photfile=None, path=None, noplot=False):
    """
    Plot a downloaded spectrum, with the photometry over plotted if a photometry file is given.
    """
    wave, flux, eflux = xp_download.read_spectrum(specfile)

    photometry = None
    if photfile is not None and os.path.isfile(photfile):
        data = ascii.read(photfile, format='fixed_width')
        photometry = (np.array(data['band']), np.array(data['flux'], dtype=float),
                      np.array(data['eflux'], dtype=float))

    pl.figure(figsize=(10, 5))
    plotting.plot_spectrum(wave, flux, eflux, photometry=photometry)

    if path is not None:
        pl.savefig(path)

    if not noplot:
        pl.show()


def plot_spectrum(args):
    show_spectrum(args.spectrum_file, photfile=args.phot_file, path=args.output_file, noplot=args.noplot)


def perform_fit(args):
    setup_file = args.setup_file
    noplot = args.noplot

    # -- load the setup file
    ifile = open(setup_file)
    setup = yaml.safe_load(ifile)
    ifile.close()

    # -- check if the provided setup is valid and provide some useful feedback to the user if not.
    validate_setup(setup)

    # -- obtain the observations
    photbands, obs, obs_err = get_observations(setup)

    # -- the Gaia XP spectrum, if requested, and the photometry that is fitted together with it
    xp_observation, photbands, obs, obs_err = get_xp_observation(setup, photbands, obs, obs_err)
    xp_likelihood = build_xp_likelihood(setup, xp_observation) if xp_observation is not None else None

    # -- perform the SED fit
    results, samples, constraints, gridnames = fit_sed(setup, photbands, obs, obs_err, xp_likelihood=xp_likelihood)

    # -- write the results
    write_results(setup, results, samples, obs, obs_err, photbands)

    # -- create plots
    plot_results(setup, results, samples, constraints, gridnames, obs, obs_err, photbands,
                 xp_likelihood=xp_likelihood)

    print("================================================================================")
    print("")
    print("Resulting parameter values and errors:")
    print("   Par             Best        Pc       emin       emax")
    for p in samples.dtype.names:
        print("   {:10s} = {}   {}   -{}   +{}".format(p, *plotting.format_parameter(p, results[p])))

    if xp_likelihood is not None:
        print("")
        print("Chi2 of the best model per data set:")
        print("   XP spectrum: {:.1f} for {} coefficients (weight {})".format(
            results['chi2_xp'][0], xp_likelihood.n_coefficients, xp_likelihood.weight))
        print("   photometry:  {:.1f} for {} bands".format(results['chi2_phot'][0], len(photbands)))

    if not noplot:
        pl.show()


def check_grids(args):
    """
    Run the check model grids function and report the results to the user.
    """
    print_bands = args.bands

    model.check_grids(print_bands=print_bands)

def copy_catalogs(args):
    """
    Run the copy_photometry_catalogs function so that the user can adapt them to their preferences.
    """
    photometry_query.copy_photometry_catalogs(overwrite=args.overwrite)


def main():
    parser = argparse.ArgumentParser(description="Speedyfit: obtaining and fitting photometric SEDs")

    subparsers = parser.add_subparsers(dest='action')

    # --setup--
    setup_parser = subparsers.add_parser('setup', help='Create yaml setup files for the SED fit')

    setup_parser.add_argument('object_name', default=None,
                             help='Name of the system resolvable by simbad, or of format J000000.0+000000.0')
    setup_parser.add_argument('-grid', default='kurucz',
                             help='The model grid to use (kurucz, munari, tmap or binary). Parameter ranges are set '
                                  'automatically based on the grid name.')
    setup_parser.add_argument('--phot', dest='photometry', action='store_true',
                              help='Query Vizier and Tap archived for photometry of this system')
    setup_parser.add_argument('--spec', dest='spectra', action='store_true',
                              help='Also download the Gaia DR4 XP coefficients and covariance of this system '
                                   '(saved as <object_name>.xp.fits)')
    setup_parser.add_argument('--nopx', dest='parallax', action='store_false',
                             help='Do NOT obtain parallax from the Gaia DR4 catalog')
    setup_parser.set_defaults(func=create_setup)

    # --photometry--
    phot_parser = subparsers.add_parser('photometry', aliases=['phot'] , help='Get photometry from catalogs')

    phot_parser.add_argument('object_name', default=None,
                             help='Name of the system resolvable by simbad, or of format J000000.0+000000.0')
    phot_parser.add_argument('-o', '-output', dest='output_file', default=None,
                               help='The output file to store the obtained photometry')
    phot_parser.add_argument('--spec', dest='spectra', action='store_true',
                             help='Also download the Gaia DR4 XP coefficients and covariance (saved next to the photometry as '
                                  '.xp.fits)')
    phot_parser.add_argument('--plot', dest='plot_spectra', action='store_true',
                             help='Plot the Gaia XP spectrum together with the photometry (implies --spec). The sampled spectrum is '
                                  'saved as .spec')
    phot_parser.add_argument('--gaia-id', dest='gaia_id', type=int, default=None,
                             help='Gaia DR4 source id to use for the spectrum instead of the closest source')
    phot_parser.set_defaults(func=get_photometry)

    # --plot spectrum--
    spec_parser = subparsers.add_parser('plotspec', help='Plot a downloaded Gaia XP spectrum')
    spec_parser.add_argument('spectrum_file', help='Spectrum file (.spec) created with: speedyfit phot --spec')
    spec_parser.add_argument('-p', '--phot', dest='phot_file', default=None,
                             help='Photometry file (.phot) to over plot on the spectrum')
    spec_parser.add_argument('-o', '-output', dest='output_file', default=None, help='Save the figure to this file')
    spec_parser.add_argument('--noplot', dest='noplot', action='store_true',
                             help="Don't show the plot, only save to disk.")
    spec_parser.set_defaults(func=plot_spectrum)

    # --fit--
    fit_parser = subparsers.add_parser('fit', help='Fit an SED based on the obtained photometry and setup file')

    fit_parser.add_argument('setup_file', default=None,
                            help='Name of the setup yaml file with all information necessary for the fit')
    fit_parser.add_argument('--noplot', dest='noplot', action='store_true',
                            help="Don't show any plots, only save to disk.")
    fit_parser.set_defaults(func=perform_fit)

    # --check grids--
    grid_parser = subparsers.add_parser('checkgrids', help='Check which model atmosphere grids are installed')

    # grid_parser.add_argument('gridname', default=None,
    #                         help='The name of the grid you want to check. If not provided all grids are listed.')
    grid_parser.add_argument('--bands', dest='bands', action='store_true',
                            help="List the photomtric bands included in the integrated lists.")
    grid_parser.set_defaults(func=check_grids)

    # --copy photometry catalogs--
    grid_parser = subparsers.add_parser('copy_catalogs', help='Copy the photometry catalogs files to the directory set '
                                                              'in the SPEEDYFIT_MODELS environment variable.')
    grid_parser.add_argument('--overwrite', dest='overwrite', action='store_true',
                            help="When set already existing catalogs files in SPEEDYFIT_MODELS will be overwritten.")
    grid_parser.set_defaults(func=copy_catalogs)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
