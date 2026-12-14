import pytest

from speedyfit import mirrors


@pytest.fixture(autouse=True)
def clear_preferred():
    mirrors._preferred.clear()


def test_failover_uses_next_server():
    calls = []

    def query(server):
        calls.append(server)
        if server == 'main':
            raise ConnectionError('down')
        return server

    assert mirrors.query_with_failover(['main', 'mirror1', 'mirror2'], query) == 'mirror1'
    assert calls == ['main', 'mirror1']


def test_failover_remembers_working_server():
    calls = []

    def query(server):
        calls.append(server)
        if server == 'main':
            raise ConnectionError('down')
        return server

    servers = ['main', 'mirror1']
    mirrors.query_with_failover(servers, query)
    calls.clear()
    mirrors.query_with_failover(servers, query)

    assert calls == ['mirror1']


def test_failover_raises_when_all_fail():
    def query(server):
        raise ConnectionError(server)

    with pytest.raises(ConnectionError, match='mirror1'):
        mirrors.query_with_failover(['main', 'mirror1'], query)
