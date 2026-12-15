"""
Access to the ESA Gaia archive, shared by the Gaia photometry and XP spectra modules.

- imports the astroquery Gaia object once, without flooding the terminal when the archive is in maintenance
- a cone search for the nearest Gaia source
- a clear error when the archive returns something other than query results
"""
import contextlib
import io

# Creating the astroquery Gaia object contacts the archive. When the archive is in maintenance, astroquery prints
# 'Archive down for maintenance' for every line of the maintenance page. Capture that and print one warning instead.
_captured = io.StringIO()
with contextlib.redirect_stdout(_captured):
    from astroquery.gaia import Gaia
if 'maintenance' in _captured.getvalue().lower():
    print("Warning: the Gaia archive reports that it is down for maintenance.")


class GaiaArchiveUnavailable(RuntimeError):
    """The Gaia archive returned something other than query results (e.g. a maintenance page)."""


UNAVAILABLE_MESSAGE = ("The Gaia archive did not return query results; it is probably down or in maintenance "
                       "(see https://gea.esac.esa.int/archive/).")

DR4_SOURCE_TABLE = 'gaiadr4.gaia_source'


def launch_query(query):
    """
    Run an ADQL query on the Gaia archive and return the results as an astropy Table.

    :raises GaiaArchiveUnavailable: when the archive does not return query results
    """
    # astroquery prints the full server response when it can not parse it, capture that output.
    captured = io.StringIO()
    try:
        with contextlib.redirect_stdout(captured):
            return Gaia.launch_job(query).get_results()
    except Exception as e:
        if 'maintenance' in captured.getvalue().lower() or 'syntax error' in str(e):
            raise GaiaArchiveUnavailable(UNAVAILABLE_MESSAGE) from e
        raise


def query_nearest_source(ra, dec, columns, radius=5.0, table=DR4_SOURCE_TABLE):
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

    results = launch_query(query)
    if len(results) == 0:
        return None
    return results[0]
