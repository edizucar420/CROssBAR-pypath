#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Offline tests of the VMH input module: no request is sent to VMH.
"""

import types

import pytest

try:

    from omnipath_resources.inputs import vmh

except ImportError:

    from pypath.inputs import vmh


@pytest.mark.parametrize(
    'scores, expected',
    [
        ((3, 3, 3, 3, 3), 'increased'),
        ((0.5, 0, None, 0, 0), 'increased'),
        ((-6, 0, 0, 0, 0), 'decreased'),
        ((-0.5, 0, 0, 0, 0), 'decreased'),
        ((-1, 0, 2, 2, 2), 'variable'),
        ((0, 0, 0, 0, 0), None),
        ((None,) * 5, None),
    ],
)
def test_direction(scores, expected):

    assert vmh._direction(scores) == expected


def _response(status, result = None, headers = ()):

    return types.SimpleNamespace(
        status = status,
        result = result,
        resp_headers = headers,
    )


@pytest.fixture
def fake_curl(monkeypatch):
    """
    Replaces ``Curl`` by a queue of responses; records calls and sleeps.
    """

    state = types.SimpleNamespace(responses = [], calls = [], sleeps = [])

    def _curl(url, **kwargs):

        state.calls.append((url, kwargs))

        return state.responses.pop(0)

    monkeypatch.setattr(vmh.curl, 'Curl', _curl)
    monkeypatch.setattr(vmh.time, 'sleep', state.sleeps.append)
    monkeypatch.setitem(vmh._RATE_STATE, 'reset', None)
    monkeypatch.delenv('VMH_API_KEY', raising = False)

    return state


def test_get_waits_for_reset(fake_curl, monkeypatch):

    monkeypatch.setattr(vmh.time, 'time', lambda: 1000)
    fake_curl.responses = [
        _response(429, headers = [b'X-RateLimit-Reset: 1100\r\n']),
        _response(200, '{"a": 1}'),
    ]

    assert vmh._get('x') == {'a': 1}
    assert fake_curl.sleeps == [105]


def test_get_raises_if_always_limited(fake_curl):

    fake_curl.responses = [_response(429) for _ in range(4)]

    with pytest.raises(RuntimeError):

        vmh._get('x')

    # no waiting after the last attempt
    assert len(fake_curl.sleeps) == 3


def test_get_errors(fake_curl):

    fake_curl.responses = [_response(404)]
    assert vmh._get('x', allow_404 = True) is None

    fake_curl.responses = [_response(500) for _ in range(4)]

    with pytest.raises(RuntimeError):

        vmh._get('x')


def test_api_key(fake_curl, monkeypatch):

    fake_curl.responses = [_response(200, '{}'), _response(200, '{}')]
    vmh._get('x')
    monkeypatch.setenv('VMH_API_KEY', 'test-key')
    vmh._get('x')
    without, with_key = (kw['req_headers'] for _, kw in fake_curl.calls)

    assert not any('x-api-key' in h for h in without)
    assert 'x-api-key: test-key' in with_key


def test_api_key_not_sent_to_ncbi(fake_curl, monkeypatch):

    monkeypatch.setenv('VMH_API_KEY', 'test-key')
    fake_curl.responses = [
        _response(
            200,
            '#MIM number\tGeneID\ttype\n'
            '138079\t2645\tgene\n'
            '125851\t2645\tphenotype\n'
            '100000\t-\tgene\n',
        ),
    ]

    assert vmh._omim_entrez() == {'138079': ['2645']}
    assert not any(
        'x-api-key' in h
        for h in fake_curl.calls[0][1]['req_headers']
    )


def test_gene_diseases_bulk(monkeypatch):

    tables = {
        'Disease': {
            'd1': {
                'abbr': ['A'],
                'name': ['Disease A'],
                'iem_code': ['IEM1'],
                'mondo': ['MONDO:1'],
                'omim_gene': ['138079', '999999'],
            },
            'd2': {'abbr': ['B'], 'name': ['No gene']},
        },
        'Gene': {'g1': {'symbol': ['GCK'], 'entrez': ['2645']}},
    }
    monkeypatch.setattr(vmh, '_sparql_table', lambda cls, props: tables[cls])
    monkeypatch.setattr(vmh, '_omim_entrez', lambda: {'138079': ['2645']})

    records = list(vmh.vmh_gene_diseases())

    assert [(r.omim_gene, r.entrez, r.gene_symbol) for r in records] == [
        ('138079', '2645', 'GCK'),
        ('999999', None, None),
    ]
    assert {(r.iem_code, r.mondo) for r in records} == {('IEM1', 'MONDO:1')}


def test_microbe_taxid_by_reconstruction_name(monkeypatch):

    monkeypatch.setattr(
        vmh,
        '_sparql',
        lambda query: [
            {'org': 'Strain one 1.2', 'taxid': '11'},
            {'org': 'Strain two', 'taxid': '22'},
            {'org': 'Strain three', 'taxid': '33'},
            {'org': 'Strain-three', 'taxid': '34'},
        ],
    )
    monkeypatch.setattr(
        vmh,
        '_paginate',
        lambda endpoint, params: [
            {
                'sourcetype': params['sourcetype'],
                'microbe': name,
                'organism': 'Strain two',
                'metabolite': 'ac',
            }
            for name in ('Strain_one_1_2', 'Strain_three')
        ],
    )

    records = list(vmh.vmh_microbe_metabolites(with_taxid = True))

    # the taxid follows `microbe`; ambiguous names stay empty
    assert [r.ncbi_taxid for r in records] == ['11', None] * 2


def test_parse_formula():

    assert vmh.parse_formula('2 atp[c] + glc_D[e] -> adp[c]') == [
        ('atp', 'c', 2.0, 'substrate'),
        ('glc_D', 'e', 1.0, 'substrate'),
        ('adp', 'c', 1.0, 'product'),
    ]
    assert vmh.parse_formula('no arrow') == []


@pytest.mark.parametrize(
    'value, expected',
    [
        ('2.7.1.1, 2.7.1.2', ('2.7.1.1', '2.7.1.2')),
        ('EC:1.1.1.35;EC:1.1.1.211;', ('1.1.1.35', '1.1.1.211')),
        ('3.6.3.44 or 3.6.3.1', ('3.6.3.44', '3.6.3.1')),
        ('EC:1.3.99.-', ('1.3.99.-',)),
        ('TCDB:2.A.29.8.3', ()),
        ('TC-3.A.1.211.1', ()),
        (None, ()),
    ],
)
def test_ec_numbers(value, expected):

    assert vmh._ec_numbers(value) == expected


def test_reaction_genes_entrez(monkeypatch):

    monkeypatch.setattr(vmh, '_entrez_symbols', lambda: {'2645': 'GCK'})
    monkeypatch.setattr(
        vmh,
        '_get',
        lambda *args, **kwargs: {
            'reactions': [
                {'id': 'HEX1', 'gene_reaction_rule': '(GCK or HK1)'},
            ],
        },
    )

    assert [(g.gene_symbol, g.entrez) for g in vmh.vmh_reaction_genes()] == [
        ('GCK', '2645'),
        ('HK1', None),
    ]


def test_user_agent_fallback(monkeypatch):

    monkeypatch.setattr(vmh.settings, 'get', lambda *args: None)

    assert vmh._headers() == ['User-Agent: Mozilla/5.0']


def test_metabolite_details(monkeypatch):

    calls = []
    record = {
        'abbreviation': 'atp',
        'cheBlId': '30616',
        'chembl': '14249',
        'drugbank': 'DB00171',
        'bindingdb': '50192459',
        'casRegistry': '56-65-5',
        'rxnav': '318',
        'synonyms': 'a***b',
    }

    def _get(endpoint, params, **kwargs):

        calls.append((endpoint, params['id']))

        return {'metData': [record]} if params['id'] == 'atp' else None

    monkeypatch.setattr(vmh, '_get', _get)
    monkeypatch.setattr(
        vmh,
        '_sparql_properties',
        lambda cls, props: {'atp': {'name': 'ATP'}, 'x': {'name': 'X'}},
    )

    bulk = list(vmh.vmh_metabolites())

    assert not calls
    assert [(m.vmh_id, m.drugbank) for m in bulk] == [
        ('atp', None),
        ('x', None),
    ]

    # all IDs come from the SPARQL list; missing records are skipped
    (atp,) = vmh.vmh_metabolites(details = True)

    assert [c[1] for c in calls] == ['atp', 'x']
    assert (
        atp.chebi, atp.chembl, atp.drugbank, atp.bindingdb, atp.cas, atp.rxcui
    ) == ('30616', '14249', 'DB00171', '50192459', '56-65-5', '318')
    assert atp.synonyms == ('a', 'b')


def test_body_locations_default(monkeypatch):

    queries = []

    def _paginate(endpoint, params):

        queries.append(params)

        return []

    monkeypatch.setattr(vmh, '_paginate', _paginate)

    list(vmh.vmh_body_locations())
    assert [q['bodyLocation'] for q in queries] == list(vmh.BODY_LOCATIONS)

    queries.clear()
    list(vmh.vmh_body_locations(locations = ['Skin']))
    list(vmh.vmh_body_locations(microbe = 'x'))
    assert queries == [{'bodyLocation': 'Skin'}, {'microbe': 'x'}]
