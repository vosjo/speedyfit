"""
Gaia DR4 photometry and parallax, queried directly from the ESA Gaia archive.

Gaia DR4 is not available on VizieR, so the main source table (gaiadr4.gaia_source) is queried over TAP.

Magnitudes are computed from the mean fluxes (e-/s) with the official DR4 v3.5 Vega zero points. The magnitudes in the
archive tables were computed with the provisional v3.4 zero points; computing them from the fluxes is equivalent to
applying the offsets that ESA gives (G +0.0036, BP +0.0060, RP +0). See https://www.cosmos.esa.int/web/gaia/dr4-passbands

The resulting magnitudes are in the GAIA4 system (GAIA4.G, GAIA4.BP, GAIA4.RP) defined in transmission_curves and
zeropoints.dat.
"""
import numpy as np

from .archive import query_nearest_source, DR4_SOURCE_TABLE


GAIA_TABLE = DR4_SOURCE_TABLE
BIBCODE = 'Gaia DR4'

# Official Gaia DR4 v3.5 Vega zero points and their errors (zeropt_v3.5.txt in the Gaia DR4 passbands archive).
ZEROPOINTS = {
    'G': (25.6273, 0.0015),
    'BP': (25.3373, 0.0021),
    'RP': (24.7747, 0.0015),
}

PHOTOMETRY_DTYPES = [('band', '<U20'), ('meas', 'f8'), ('emeas', 'f8'), ('unit', '<U10'), ('distance', 'f8'),
                     ('bibcode', '<U20')]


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
