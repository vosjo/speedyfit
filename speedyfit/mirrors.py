"""
Fall back to mirror servers when the main CDS servers (SIMBAD, VizieR) in Strasbourg are not available.

See https://simbad.u-strasbg.fr/ and https://cds.unistra.fr/ for the list of mirrors. The servers are tried in order.
The server that last worked is remembered and tried first on the next query, so a down main server only costs a failed
request once.

The NAOJ and China-VO VizieR mirrors are not included: they were not reachable over https when tested.

Note: the large VizieR catalogues (e.g. Gaia DR3, I/355) are not available on all VizieR mirrors.
"""


SIMBAD_SERVERS = [
    'simbad.cds.unistra.fr',  # main
    'simbad.harvard.edu',  # CfA Harvard (astroquery name for simbad.cfa.harvard.edu)
    'simbad.idia.ac.za',  # IDIA, South Africa
]

VIZIER_SERVERS = [
    'vizier.cds.unistra.fr',  # main
    'vizier.cfa.harvard.edu',  # CfA Harvard
    'vizier.idia.ac.za',  # IDIA, South Africa
]

_preferred = {}


def _ordered(servers):
    """Servers with the last one that worked first."""
    first = _preferred.get(tuple(servers))
    if first in servers:
        return [first] + [s for s in servers if s != first]
    return list(servers)


def query_with_failover(servers, query):
    """
    Run query(server) for each server until one succeeds.

    :param servers: list of server host names, in order of preference
    :param query: function taking a server host name and returning the result. Any exception means failure.
    :return: result of the first successful query
    :raises: the last exception if all servers failed
    """
    last_error = None
    for server in _ordered(servers):
        try:
            result = query(server)
        except Exception as e:
            print(f"Query to {server} failed ({type(e).__name__}), trying next server if available.")
            last_error = e
            continue

        _preferred[tuple(servers)] = server
        return result

    raise last_error


def simbad_query_object(objectname):
    """
    Query SIMBAD for an object, using a mirror if the main server is down.
    """
    from astroquery.simbad import Simbad

    def query(server):
        simbad = Simbad()
        simbad.server = server
        result = simbad.query_object(objectname)
        if result is None or len(result) == 0:
            # a server that answers but does not know the object is not a failure of the server.
            return None
        return result

    return query_with_failover(SIMBAD_SERVERS, query)


def vizier_query(query, **kwargs):
    """
    Run query(vizier) with a Vizier instance, using a mirror if the main server is down.

    :param query: function taking a configured Vizier instance and returning the result.
    :param kwargs: keywords passed to the Vizier constructor, e.g. columns.
    """
    from astroquery.vizier import Vizier

    return query_with_failover(VIZIER_SERVERS, lambda server: query(Vizier(vizier_server=server, **kwargs)))
