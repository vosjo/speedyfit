"""
Gaia DR4 photometry and parallax, queried directly from the ESA Gaia archive.

Gaia DR4 is not available on VizieR, so the main source table (gaiadr4.gaia_source) is queried over TAP.

Magnitudes are computed from the mean fluxes (e-/s) with the official DR4 v3.5 Vega zero points. The magnitudes in the
archive tables were computed with the provisional v3.4 zero points; computing them from the fluxes is equivalent to
applying the offsets that ESA gives (G +0.0036, BP +0.0060, RP +0). See https://www.cosmos.esa.int/web/gaia/dr4-passbands

The resulting magnitudes are in the GAIA4 system (GAIA4.G, GAIA4.BP, GAIA4.RP) defined in transmission_curves and
zeropoints.dat.
"""
import contextlib
import io

import numpy as np

# astroquery prints the full server response when it can not parse it, which floods the terminal with the HTML
# of the archive maintenance page. Capture that output and report a short message instead.
captured = io.StringIO()
with contextlib.redirect_stdout(captured):
    from astroquery.gaia import Gaia
if 'maintenance' in captured.getvalue().lower():
    print("Warning: the Gaia archive reports that it is down for maintenance.")


class GaiaArchiveUnavailable(RuntimeError):
    """The Gaia archive returned something other than query results (e.g. a maintenance page)."""

UNAVAILABLE_MESSAGE = ("The Gaia archive did not return query results; it is probably down or in maintenance "
                       "(see https://gea.esac.esa.int/archive/).")


GAIA_TABLE = 'gaiadr4.gaia_source'
BIBCODE = 'Gaia DR4'

# Official Gaia DR4 v3.5 Vega zero points and their errors (zeropt_v3.5.txt in the Gaia DR4 passbands archive).
ZEROPOINTS = {
    'G': (25.6273, 0.0015),
    'BP': (25.3373, 0.0021),
    'RP': (24.7747, 0.0015),
}

PHOTOMETRY_DTYPES = [('band', '<U20'), ('meas', 'f8'), ('emeas', 'f8'), ('unit', '<U10'), ('distance', 'f8'),
                     ('bibcode', '<U20')]


def query_nearest_source(ra, dec, columns, radius=5.0, table=GAIA_TABLE):
    """
    Return the requested columns of the Gaia source closest to (ra, dec), or None if there is no source within radius.

    :param ra: right ascension in degrees
    :param dec: declination in degrees
    :param columns: list of column names to return
    :param radius: search radius in arcsec
    :param table: Gaia archive table to search
    :return: astropy Row with the columns and 'dist' (degrees), or None
    """
    query = """SELECT TOP 1 {columns},
        DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.8f}, {dec:.8f})) AS dist
        FROM {table}
        WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.8f}, {dec:.8f}, {rad:.8f}))
        ORDER BY dist""".format(columns=', '.join(columns), ra=float(ra), dec=float(dec),
                                rad=float(radius) / 3600., table=table)

    # astroquery prints the full server response when it can not parse it, which floods the terminal with the HTML
    # of the archive maintenance page. Capture that output and report a short message instead.
    captured = io.StringIO()
    try:
        with contextlib.redirect_stdout(captured):
            results = Gaia.launch_job(query).get_results()
    except Exception as e:
        if 'maintenance' in captured.getvalue().lower() or 'syntax error' in str(e):
            raise GaiaArchiveUnavailable(UNAVAILABLE_MESSAGE) from e
        raise

    if len(results) == 0:
        return None
    return results[0]


def flux_to_mag(flux, flux_error, band):
    """
    Convert a Gaia DR4 mean flux (e-/s) to a Vega magnitude with the v3.5 zero point.

    The error includes the zero point error, as recommended for Gaia photometry.
    """
    zp, e_zp = ZEROPOINTS[band]
    mag = -2.5 * np.log10(flux) + zp
    e_mag = np.sqrt((2.5 / np.log(10) * flux_error / flux) ** 2 + e_zp ** 2)
    return mag, e_mag


def _valid(value):
    return value is not None and not np.ma.is_masked(value) and np.isfinite(value)


def get_gaia_photometry(ra, dec, radius=5.0):
    """
    Get the Gaia DR4 G, BP and RP photometry of the source closest to (ra, dec).

    :param ra: right ascension in degrees
    :param dec: declination in degrees
    :param radius: search radius in arcsec
    :return: numpy record array in the format used by photometry_query (band, meas, emeas, unit, distance, bibcode).
             Empty if no source was found.
    """
    columns = ['source_id']
    for band in ZEROPOINTS:
        columns += [f'phot_{band.lower()}_mean_flux', f'phot_{band.lower()}_mean_flux_error']

    row = query_nearest_source(ra, dec, columns, radius=radius)
    if row is None:
        print(f"No Gaia DR4 source found within {radius} arcsec.")
        return np.array([], dtype=PHOTOMETRY_DTYPES)

    distance = float(row['dist']) * 3600.
    print(f"{GAIA_TABLE}: source {int(row['source_id'])} at {distance:.2f} arcsec")

    photometry = []
    for band in ZEROPOINTS:
        flux = row[f'phot_{band.lower()}_mean_flux']
        flux_error = row[f'phot_{band.lower()}_mean_flux_error']

        if not (_valid(flux) and _valid(flux_error)) or flux <= 0:
            continue

        mag, e_mag = flux_to_mag(float(flux), float(flux_error), band)
        photometry.append(('GAIA4.' + band, mag, e_mag, 'mag', distance, BIBCODE))

    return np.array(photometry, dtype=PHOTOMETRY_DTYPES)


def get_gaia_parallax(ra, dec, radius=5.0):
    """
    Get the Gaia DR4 parallax and error (mas) of the source closest to (ra, dec).

    No parallax zero point correction is applied: the Lindgren et al. (2021) correction was derived for (E)DR3.

    :return: parallax, parallax_error, or (None, None) if no source or parallax was found.
    """
    row = query_nearest_source(ra, dec, ['source_id', 'parallax', 'parallax_error'], radius=radius)

    if row is None or not (_valid(row['parallax']) and _valid(row['parallax_error'])):
        return None, None

    return float(row['parallax']), float(row['parallax_error'])
