"""
Download of Gaia DR4 (default) or DR3 low resolution (BP/RP, XP) calibrated spectra.

The spectra are retrieved with GaiaXPy and stored in a fixed width text file with the columns
wave (AA), flux (erg/s/cm2/AA) and eflux (erg/s/cm2/AA), consistent with the units used for the photometry.
"""
import numpy as np
import contextlib
import io

from astropy.io import ascii
from astropy.table import Table

from gaiaxpy import calibrate

from speedyfit.gaia_photometry import query_nearest_source

# astroquery prints the full server response when it can not parse it, which floods the terminal with the HTML
# of the archive maintenance page. Capture that output and report a short message instead.
captured = io.StringIO()
with contextlib.redirect_stdout(captured):
    from astroquery.gaia import Gaia
if 'maintenance' in captured.getvalue().lower():
    print("Warning: the Gaia archive reports that it is down for maintenance.")


# GaiaXPy returns flux in W / m2 / nm and wavelengths in nm.
# 1 W/m2/nm = 1e7 erg/s / 1e4 cm2 / 10 AA = 100 erg/s/cm2/AA
FLUX_CONVERSION = 100.0
NM_TO_AA = 10.0


DEFAULT_RELEASE = 'dr4'


def _has_xp_spectrum(Gaia, source_id, release):
    """Check in the Gaia archive if the source has an XP spectrum."""
    if release == 'dr3':
        query = "SELECT has_xp_continuous FROM gaiadr3.gaia_source WHERE source_id={}".format(int(source_id))
        result = Gaia.launch_job(query).get_results()
        return len(result) > 0 and bool(result['has_xp_continuous'][0])

    # DR4 has no has_xp_continuous flag. Sources with an XP spectrum are listed in the xp_summary table.
    query = "SELECT TOP 1 source_id FROM gaia{}.xp_summary WHERE source_id={}".format(release, int(source_id))
    return len(Gaia.launch_job(query).get_results()) > 0


def find_gaia_source(ra, dec, radius=5.0, release=DEFAULT_RELEASE):
    """
    Find the Gaia source closest to the given coordinates.

    :param ra: right ascension in degrees
    :param dec: declination in degrees
    :param radius: search radius in arcsec
    :param release: Gaia data release: 'dr4' (default) or 'dr3'
    :return: (source_id, distance in arcsec, G magnitude, has_xp), or None if no source was found.
    """
    _check_release(release)

    row = query_nearest_source(ra, dec, ['source_id', 'phot_g_mean_mag'], radius=radius,
                               table=f'gaia{release}.gaia_source')
    if row is None:
        return None

    source_id = int(row['source_id'])

    return source_id, float(row['dist']) * 3600., float(row['phot_g_mean_mag']), \
        _has_xp_spectrum(Gaia, source_id, release)


def _check_release(release):
    if release not in ('dr3', 'dr4'):
        raise ValueError(f"Unknown Gaia release: {release}. Use 'dr4' or 'dr3'.")


def get_gaia_spectrum(source_id, release=DEFAULT_RELEASE):
    """
    Download and calibrate the Gaia XP spectrum of a source.

    DR4 spectra are sampled from 336 to 1020 nm in 1 nm steps (685 points), DR3 spectra in 2 nm steps (343 points).

    :param source_id: Gaia source id in the given release
    :param release: Gaia data release: 'dr4' (default) or 'dr3'
    :return: astropy Table with columns wave [AA], flux [erg/s/cm2/AA], eflux [erg/s/cm2/AA]
    """
    _check_release(release)

    spectra, sampling = calibrate([int(source_id)], release=release, save_file=False, disable_info=True)

    if len(spectra) == 0:
        raise ValueError(f"GaiaXPy returned no spectrum for Gaia {release.upper()} {source_id}.")

    wave = np.asarray(sampling, dtype=float) * NM_TO_AA
    flux = np.asarray(spectra['flux'].iloc[0], dtype=float) * FLUX_CONVERSION
    eflux = np.asarray(spectra['flux_error'].iloc[0], dtype=float) * FLUX_CONVERSION

    table = Table([wave, flux, eflux], names=['wave', 'flux', 'eflux'])
    table.meta['source_id'] = int(source_id)
    table.meta['release'] = release.upper()
    return table


def get_spectrum(objectname=None, filename=None, source_id=None, radius=5.0, release=DEFAULT_RELEASE):
    """
    Download the Gaia XP spectrum of an object, and optionally write it to a file.

    Provide either the name of the object (resolvable by Simbad, or of format J000000.0+000000.0), or the Gaia
    source_id directly. With a name, the closest Gaia source within radius (arcsec) is used. The release is
    Gaia DR4 unless 'dr3' is requested.

    :return: astropy Table with columns wave, flux, eflux, or None if no spectrum is available.
    """
    if source_id is None:
        from speedyfit.photometry_query import get_coordinate

        ra, dec = get_coordinate(objectname)
        found = find_gaia_source(ra, dec, radius=radius, release=release)

        if found is None:
            print(f"No Gaia {release.upper()} source found within {radius} arcsec of {objectname}.")
            return None

        source_id, dist, gmag, has_xp = found
        print(f"Closest Gaia {release.upper()} source: {source_id} (G={gmag:.2f}, {dist:.2f} arcsec from the target)")

        if not has_xp:
            print(f"Gaia {release.upper()} {source_id} has no XP spectrum.")
            return None

    spectrum = get_gaia_spectrum(source_id, release=release)

    if filename is not None:
        write_spectrum(spectrum, filename)
        print(f"Written Gaia {release.upper()} XP spectrum to {filename}")

    return spectrum


def write_spectrum(spectrum, filename):
    """
    writes a astropy Table to ascii file.
    """
    ascii.write(spectrum, filename, format='fixed_width', overwrite=True)


def read_spectrum(filename):
    """
    Read a spectrum file written by write_spectrum.

    :return: wave [AA], flux, eflux (arrays)
    """
    data = ascii.read(filename, format='fixed_width')
    return np.array(data['wave']), np.array(data['flux']), np.array(data['eflux'])
