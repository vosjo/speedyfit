import os
import sys
import time
import shutil

import numpy as np

from astropy.io import fits
from astropy.table import Table

from multiprocessing import cpu_count, Manager, Process

from speedyfit import model, reddening, filters


def get_responses(responses=None, wave=(0, np.inf)):
    """
    Get a list of response functions and their information.

    You can specify bandpass systems (e.g. GENEVA) and then all Geveva filters
    will be collected. You can also specific specific bandpasses (e.g. GENEVA.V),
    in which case only that one will be returned. The default C{None} returns
    all systems except some Hubble ones.

    You can also set responses to C{None} and give a wavelength range for filter
    selection.

    Example input for C{responses} are:

    >>> responses = ['GENEVA.V','2MASS.J']
    >>> responses = ['GENEVA','2MASS.J']
    >>> responses = ['BOXCAR','STROMGREN']
    >>> responses = None

    @param responses: a list of filter systems of passbands
    @type responses: list of str
    @param add_spectrophotometry: add spectrophotometric filters to the filter list
    @type add_spectrophotometry: bool
    @param wave: wavelength range
    @type wave: tuple (float,float)
    """

    # -- if no responses are given, select using wavelength range
    if responses is None:
        responses = filters.list_response(wave_range=(wave[0], wave[-1]))
    else:
        responses_ = []
        for resp in responses:
            print('... subselection: {}'.format(resp))
            responses_ += filters.list_response(resp)
        responses = responses_
    # -- get information on the responses
    responses = [resp for resp in responses if not (
            ('ACS' in resp) or ('WFPC' in resp) or ('STIS' in resp) or ('ISOCAM' in resp) or ('NICMOS' in resp))]

    print('Selected response curves: {}'.format(', '.join(responses)))

    return responses


def get_threads(threads, max=np.inf):
    """
    Reads the threadcount, and returns an integer
    accepts: <integer>, 'max', 'half', 'safe'
       max: all cpus are used
       half: half of the cpus are used
       safe: all but one of the cpus are used
    """
    if threads == 'max':
        threads = cpu_count()
    elif threads == 'half':
        threads = cpu_count() / 2
    elif threads == 'safe':
        threads = cpu_count() - 1
    threads = int(threads)

    if threads > max:
        threads = max

    return threads


# def calc_integrated_grid(threads=1, ebvs=None, law='fitzpatrick2004', Rv=3.1, responses=None, update=False, grid=None):
#
#     # get the teff and logg combinations of the grid
#     teffs, loggs = model.get_grid_dimensions(grid=grid)
#
#     def process_ebvs(wave, flux, ebvs):
#
#         arr = []
#
#         for ebv in ebvs:
#             # redden the flux
#             flux_ = reddening.redden(flux, wave=wave, ebv=ebv, rtype='flux', law=law, Rv=Rv)
#
#             # calculate synthetic fluxes
#             synflux = model.synthetic_flux(wave, flux_, responses)
#
#             arr.append([np.concatenate(([ebv], synflux))])
#
#         return arr
#
#     for teff, logg in zip(teffs, loggs):
#
#         # get the spectrum
#         wave, flux = model.get_table(grid=grid, teff=teff, logg=logg)
#
#         results = process_ebvs(wave, flux, ebvs)

        

def calc_integrated_grid(threads=1, ebvs=np.r_[0:2.01:0.01], law='fitzpatrick2004', Rv=3.1, responses=None, grid=None):
    """
    Integrate an entire SED grid over all passbands and save to a FITS file.

    The output file can be used to fit SEDs more efficiently, since integration
    over the passbands has already been carried out.

    WARNING: this function can take a long time to compute!

    Extra keywords can be used to specify the grid.

    :param threads: number of threads
    :type threads; integer, 'max', 'half' or 'safe'
    :param ebvs: reddening parameters to include
    :type ebvs: numpy array
    :param law: interstellar reddening law to use
    :type law: string (valid law name, see C{reddening.py})
    :param Rv: Rv value for reddening law
    :type Rv: float
    :param responses: respons curves to add (if None, add all)
    :type responses: list of strings
    """

    # -- select number of threads
    threads = get_threads(threads, max=len(ebvs))

    # -- Get the grid, extract the different teff and logg combinations provided and load the first model to check
    #    which photbands can be calculated.
    gridfile = model.get_grid_file(integrated=False, grid=grid)
    ff = fits.open(gridfile)
    data = ff[1].data
    wave, flux = data['wavelength'], data['flux']

    teffs = []
    loggs = []
    hdus = []
    for hdu in ff[1:]:
        teffs.append(float(hdu.header['TEFF']))
        loggs.append(float(hdu.header['LOGG']))
        hdus.append(hdu)

    responses = get_responses(responses=responses, wave=wave)

    # -- definition of one process for multi processing:
    def do_ebv_process(ebvs, arr, responses):
        # Run over all reddening values, calculate the reddened model and integrate it over all photbands.
        for ebv in ebvs:
            # redden the model
            flux_ = reddening.redden(flux, wave=wave, ebv=ebv, rtype='flux', law=law, Rv=Rv)

            # calculate synthetic fluxes
            synflux = filters.synthetic_flux(wave, flux_, responses)

            # append to results
            arr.append([np.concatenate(([ebv], synflux))])

    # -- prepare the array containing the integrated fluxes
    #   (1 row per model, 1 column for each response curve and teff, logg, ebv and total luminosity)
    output = np.zeros((len(teffs) * len(ebvs), 4 + len(responses)))
    start = 0

    # also track possible errors
    exceptions = 0
    exceptions_logs = []

    print('Total number of tables: %i ' % (len(teffs)))
    c0 = time.time()
    for i, (teff, logg, hdu) in enumerate(zip(teffs, loggs, hdus)):
        if i > 0:
            print('%s %s %s %s: ET %d seconds' % (teff, logg, i, len(teffs), (time.time() - c0) / i * (len(teffs) - i)))

        # -- get model SED and absolute luminosity
        wave, flux = hdu.data['wavelength'], hdu.data['flux']
        Labs = model.luminosity(wave, flux)

        # -- threaded calculation over all E(B-V)s
        manager = Manager()
        arr = manager.list([])
        all_processes = []
        for j in range(threads):
            all_processes.append(Process(target=do_ebv_process, args=(ebvs[j::threads], arr, responses)))
            all_processes[-1].start()
        for p in all_processes:
            p.join()

        try:
            # -- collect the results and add them to 'output'
            arr = np.vstack([row for row in arr])
            sa = np.argsort(arr[:, 0]) # sort on ebv
            arr = arr[sa]
            output[start:start + arr.shape[0], :3] = teff, logg, Labs
            output[start:start + arr.shape[0], 3:] = arr
            start += arr.shape[0]
        except:
            print('Exception in calculating Teff=%f, logg=%f' % (teff, logg))
            print('Exception: %s' % (sys.exc_info()[1]))
            exceptions = exceptions + 1
            exceptions_logs.append(sys.exc_info()[1])

    # -- close the fits file with the model
    ff.close()

    # -- create Table object and add header info to the table
    output = Table(data=output, names=['teff', 'logg', 'Labs', 'ebv'] + responses)
    output.meta['gridfile'] = (os.path.basename(gridfile), 'original model file')
    output.meta['GRID'] = (grid, 'name of the model grid')
    output.meta['fluxtype'] = ('Flambda', 'units of the flux')
    output.meta['redlaw'] = (law, 'interstellar reddening law')
    output.meta['rv'] = (Rv, 'interstellar reddening parameter')

    # -- create the name of the output file and safe to disk
    outfile = 'i{0}'.format(os.path.basename(gridfile))
    outfile = os.path.splitext(outfile)
    outfile = outfile[0] + '_law{0}_Rv{1:.2f}'.format(law, Rv) + outfile[1]
    if os.path.isfile(outfile):
        print('Precaution: making original grid backup at {0}.backup'.format(outfile))
        shutil.copy(outfile, outfile + '.backup')
    output.write(outfile, overwrite=True)

    # # -- make FITS columns
    # output = output.T
    # cols = [fits.Column(name='teff', format='E', array=output[0]),
    #         fits.Column(name='logg', format='E', array=output[1]),
    #         fits.Column(name='ebv', format='E', array=output[3]),
    #         fits.Column(name='Labs', format='E', array=output[2])]
    # for i, photband in enumerate(responses):
    #     cols.append(fits.Column(name=photband, format='E', array=output[4 + i]))
    #
    # # -- make FITS extension and write grid/reddening specifications to header
    # table = fits.TableHDU.from_columns(fits.ColDefs(cols))
    # table.header.update(gridfile=os.path.basename(gridfile))
    # table.header.update(GRID=(grid, 'name of the model grid'),
    #                     FLUXTYPE=('Flambda', 'units of the flux'),
    #                     REDLAW=(law, 'interstellar reddening law'),
    #                     RV=(Rv, 'interstellar reddening parameter'))
    # # -- make/update complete FITS file
    # if os.path.isfile(outfile):
    #     os.remove(outfile)
    #     print('Removed existing file: %s' % (outfile))

    # hdulist = fits.HDUList([])
    # hdulist.append(fits.PrimaryHDU(np.array([[0, 0]])))
    # hdulist.append(table)
    # hdulist.writeto(outfile)
    print("Written output to %s" % outfile)

    print('Encountered %s exceptions!' % exceptions)
    for i in exceptions_logs:
        print('ERROR\n', i)

    return outfile


def add_bands_to_integrated_grid(integrated_file, raw_file, responses, overwrite_bands=False, check_band=None,
                                 check_rows=20, backup=True):
    """
    Add photometric pass bands to an existing integrated grid, without recomputing the bands it already has.

    For every row (teff, logg, ebv) of the integrated grid, the matching model from the raw grid is reddened with the
    same law and Rv as the integrated grid (read from its header) and integrated over the new pass bands. All other
    columns are kept exactly as they are.

    The original file is copied to <integrated_file>.backup before it is updated. An existing backup is never
    overwritten.

    :param integrated_file: path to the integrated grid (i<grid>_law..._Rv....fits)
    :param raw_file: path to the raw model grid it was computed from
    :param responses: list of pass bands to add, e.g. ['GAIA4.G', 'GAIA4.BP', 'GAIA4.RP']
    :param overwrite_bands: if True, recompute bands that are already in the grid; otherwise they are skipped
    :param check_band: if given, do not write anything. Instead recompute this existing band for check_rows random
                       rows and report the relative difference with the stored values. Use this to verify that the
                       method reproduces the grid.
    :param check_rows: number of rows used by check_band
    :param backup: make a backup of the integrated grid before updating it
    :return: list of the bands that were added (or the relative differences when check_band is given)
    """
    table = Table.read(integrated_file, hdu=1)
    law = table.meta.get('REDLAW', 'fitzpatrick2004')
    Rv = float(table.meta.get('RV', 3.1))

    if check_band is not None:
        if check_band not in table.colnames:
            raise ValueError(f"Band {check_band} is not in {integrated_file}, it can not be used as a check.")
        rows = np.random.default_rng(1).choice(len(table), size=min(check_rows, len(table)), replace=False)
        bands = [check_band]
    else:
        bands = [b for b in responses if overwrite_bands or b not in table.colnames]
        skipped = [b for b in responses if b not in bands]
        if skipped:
            print(f"Already in the grid, skipped: {', '.join(skipped)}")
        if not bands:
            print("Nothing to add.")
            return []
        rows = np.arange(len(table))

    print(f"{os.path.basename(integrated_file)}: {len(rows)} rows, law={law}, Rv={Rv}, bands: {', '.join(bands)}")

    # -- map the (teff, logg) of every raw model to its extension
    with fits.open(raw_file) as raw:
        models = {}
        for i, hdu in enumerate(raw[1:], start=1):
            models[(float(hdu.header['TEFF']), float(hdu.header['LOGG']))] = i

        keys = np.array(list(models.keys()))
        new_values = np.full((len(rows), len(bands)), np.nan)

        # -- group the rows by model, so that each model is read once
        row_teff, row_logg, row_ebv = table['teff'][rows], table['logg'][rows], table['ebv'][rows]
        unique_models = np.unique(np.vstack([row_teff, row_logg]).T, axis=0)

        c0 = time.time()
        for n, (teff, logg) in enumerate(unique_models):
            match = np.where(np.isclose(keys[:, 0], teff, rtol=1e-6) & np.isclose(keys[:, 1], logg, rtol=1e-6))[0]
            if len(match) == 0:
                print(f"No raw model for teff={teff}, logg={logg}: these rows are set to NaN")
                continue
            hdu = raw[models[tuple(keys[match[0]])]]
            wave, flux = hdu.data['wavelength'], hdu.data['flux']

            for j in np.where((row_teff == teff) & (row_logg == logg))[0]:
                flux_ = reddening.redden(flux, wave=wave, ebv=row_ebv[j], rtype='flux', law=law, Rv=Rv)
                new_values[j] = filters.synthetic_flux(wave, flux_, bands)

            if n % 25 == 0 and n > 0:
                remaining = (time.time() - c0) / n * (len(unique_models) - n)
                print(f"  {n}/{len(unique_models)} models, about {remaining:.0f} s remaining")

    if check_band is not None:
        stored = np.array(table[check_band][rows], dtype=float)
        rel = np.abs(new_values[:, 0] - stored) / np.abs(stored)
        print(f"Check {check_band} on {len(rows)} rows: median relative difference {np.nanmedian(rel):.2e}, "
              f"max {np.nanmax(rel):.2e}")
        return rel

    n_nan = np.sum(np.isnan(new_values), axis=0)
    for band, nn in zip(bands, n_nan):
        if nn:
            print(f"Warning: {band} has {nn} NaN values")

    if backup:
        backup_file = integrated_file + '.backup'
        if os.path.exists(backup_file):
            print(f"Backup {backup_file} already exists, not overwriting it.")
        else:
            shutil.copy(integrated_file, backup_file)
            print(f"Backup written to {backup_file}")

    dtype = table['teff'].dtype
    for i, band in enumerate(bands):
        table[band] = new_values[:, i].astype(dtype)

    tmp_file = integrated_file + '.tmp'
    table.write(tmp_file, format='fits', overwrite=True)
    os.replace(tmp_file, integrated_file)
    print(f"Added {', '.join(bands)} to {integrated_file}")

    return bands


def check_grid(grid):
    """
    Check if the grid with integrated photometry calculated with calc_integrated_grid
    has all header information, and if all models succeeded.
    """
    print('Checking grid: {}'.format(grid))

    hdulist = fits.open(grid, mode='update')
    names = hdulist[1].columns.names
    for i, name in enumerate(names):
        if name.lower() in ['teff', 'logg', 'ebv', 'labs', 'vrad', 'rv', 'z']:
            names[i] = name.lower()
    cols = [fits.Column(name=name, format='E', array=hdulist[1].data.field(name)) for name in names]
    N = len(hdulist[1].data)

    keys = [key.lower() for key in hdulist[1].header.keys()]

    if 'z' not in hdulist[1].header:
        hdulist[1].header['Z'] = 0.0
        print('Adding metallicity (Z={}) to header!'.format(hdulist[1].header['Z']))

    if 'Rv' not in hdulist[1].header:
        hdulist[1].header['Rv'] = 3.1
        print('Adding Rv (Rv={}) to header!'.format(hdulist[1].header['Rv']))

    if 'z' not in names:
        z = hdulist[1].header.get('z', 0.0)
        print('Adding metallicity from header {}'.format(z))
        cols.append(fits.Column(name='z', format='E', array=np.ones(N) * z))
    else:
        print("Metallicity already in there")
    if 'vrad' not in names:
        vrad = 0.
        print('Adding radial velocity {}'.format(vrad))
        cols.append(fits.Column(name='vrad', format='E', array=np.ones(N) * vrad))
    else:
        print("Radial velocity already in there")

    fix_rv = False
    if 'rv' not in names:
        if 'rv' in keys:
            rv = hdulist[1].header['Rv']
            print("Adding interstellar Rv from header {}".format(rv))
        else:
            rv = 3.1
            print("Adding default interstellar Rv {}".format(rv))
        cols.append(fits.Column(name='rv', format='E', array=np.ones(N) * rv))
    elif not hdulist[1].header['Rv'] == hdulist[1].data.field('rv')[0]:
        rv = hdulist[1].header['Rv']
        fix_rv = rv
        print('Correcting interstellar Rv with {}'.format(rv))
    else:
        print("Interstellar Rv already in there")

    table = fits.TableHDU.from_columns(fits.ColDefs(cols))
    if fix_rv:
        table.data.field('rv')[:] = rv
    fake_keys = [key.lower() for key in table.header.keys()]

    # make sure all keywords set above are also in the new table header
    table.header.update(hdulist[1].header)

    # now update header keywords related to the created table
    for key in hdulist[1].header.keys():
        if not key.lower() in fake_keys:
            if len(key) > 8:
                key = 'HIERARCH ' + key
            table.header.update(key=hdulist[1].header[key])
    hdulist[1] = table

    logstring = "Axis:\n"
    for name in hdulist[1].columns.names:
        if name.islower() and not name == 'labs':
            ax = np.unique(hdulist[1].data.field(name))
            logstring += "\t\t{} {} {} {}\n".format(name, len(ax), min(ax), max(ax))
    print(logstring)

    keep = hdulist[1].data.field('teff') > 0
    print('Removing {}/{} false entries'.format(sum(~keep), len(keep)))
    hdulist[1].data = hdulist[1].data[keep]
    hdulist.flush()
    hdulist.close()


if __name__=="__main__":

    responses = ['GALEX', 'IUE', 'STROMGREN', 'JOHNSON', 'GAIA4', 'GAIA3E', 'GAIA2', 'SKYMAPPER', 'APASS', 'SDSS', '2MASS', 'WISE']
    evbs = np.r_[0:1.02:0.05]

    # Blackbody
    # calc_integrated_grid(threads=6, ebvs=evbs, law='fitzpatrick2004', Rv=3.1,
    #                      responses=responses, grid='blackbody')

    # # TMAP
    # calc_integrated_grid(threads=6, ebvs=evbs, law='fitzpatrick2004', Rv=3.1,
    #                      responses=responses, grid='tmap')

    # # Kurucz
    # calc_integrated_grid(threads=6, ebvs=evbs, law='fitzpatrick2004', Rv=3.1,
    #                      responses=responses, grid='kurucz')

    # # Munari
    # calc_integrated_grid(threads=6, ebvs=evbs, law='fitzpatrick2004', Rv=3.1,
    #                      responses=responses, grid='munari')

    # Koester
    calc_integrated_grid(threads=6, ebvs=evbs, law='fitzpatrick2004', Rv=3.1,
                         responses=responses, grid='koester')