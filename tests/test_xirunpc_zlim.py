"""
Tests for the --zlim handling in scripts/xirunpc.py (parse_zlims, resolve_zlims).

Run with:  pytest tests/test_xirunpc_zlim.py -v

xirunpc.py and LSS.cosmodesi_io_tools import the full clustering stack (pycorr, astropy, ...),
so instead of importing them, only the functions under test are loaded from the source files.
That way the tests run in any environment with pytest, without the DESI stack.
"""

import ast
import logging
import random
import sys
import types
from pathlib import Path

import pytest


REPO = Path(__file__).resolve().parents[1]
XIRUNPC = REPO / 'scripts' / 'xirunpc.py'
IO_TOOLS = REPO / 'py' / 'LSS' / 'cosmodesi_io_tools.py'


def load_functions(path, names, namespace):
    """Execute only the top-level function definitions `names` from `path` in `namespace`."""
    tree = ast.parse(path.read_text(), filename=str(path))
    nodes = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
    missing = set(names) - {node.name for node in nodes}
    assert not missing, 'functions {} not found in {}'.format(missing, path)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), 'exec'), namespace)
    return namespace


io = types.SimpleNamespace(get_zlims=load_functions(IO_TOOLS, ['get_zlims'], {'logger': logging.getLogger('test')})['get_zlims'])
_ns = load_functions(XIRUNPC, ['parse_zlims', 'resolve_zlims'], {'sys': sys, 'io': io})
parse_zlims = _ns['parse_zlims']
resolve_zlims = _ns['resolve_zlims']


def old_resolve_zlims(zlim, tracer, tracer2=None, option=None):
    """
    Reference: the --zlim logic before the zmin:zmax syntax was added
    (scripts/xirunpc.py on main at d65378d6), rewritten as a function.
    """
    if zlim is None:
        zlims = io.get_zlims(tracer, tracer2=tracer2)
    elif not zlim[0].replace('.', '').isdigit():
        if option is not None:
            sys.exit('conflicting options, need to fix code if both are needed')
        option = zlim[0]
        zlims = io.get_zlims(tracer, tracer2=tracer2, option=option)
    else:
        zlims = [float(z) for z in zlim]
    zlims = list(zip(zlims[:-1], zlims[1:]))
    return zlims, option


TRACERS = ['LRG', 'ELG', 'ELG_LOPnotqso', 'QSO', 'BGS_BRIGHT-21.5']
NAMED_OPTIONS = ['highz', 'lowz', 'fullonly', 'safez', 'smallshells', 'extended',
                 # combined / catalog options passed via --zlim in the repo's scripts or read by cosmodesi_io_tools
                 'extended_elgzmask', 'smallshells_elgzmask', 'noNorth', 'elgzcatas', 'ntile=3', 'ntile>2']


# ---------------------------------------------------------------- backwards compatibility

@pytest.mark.parametrize('tracer', TRACERS)
def test_default_matches_old(tracer):
    assert resolve_zlims(None, tracer) == old_resolve_zlims(None, tracer)


@pytest.mark.parametrize('tracer2', [None, 'ELG', 'QSO'])
@pytest.mark.parametrize('tracer', TRACERS)
@pytest.mark.parametrize('name', NAMED_OPTIONS)
def test_named_option_matches_old(tracer, tracer2, name):
    assert resolve_zlims([name], tracer, tracer2=tracer2) == old_resolve_zlims([name], tracer, tracer2=tracer2)


def test_named_option_ignores_following_tokens_like_old():
    zlim = ['highz', '0.1', '0.2:0.3']
    assert resolve_zlims(zlim, 'QSO') == old_resolve_zlims(zlim, 'QSO')


@pytest.mark.parametrize('resolve', [resolve_zlims, old_resolve_zlims])
def test_named_option_conflicting_with_option_exits(resolve):
    with pytest.raises(SystemExit):
        resolve(['highz'], 'QSO', option='something')


def test_option_passed_through_for_numeric_zlim():
    assert resolve_zlims(['0.4', '0.6'], 'LRG', option='opt') == old_resolve_zlims(['0.4', '0.6'], 'LRG', option='opt')


@pytest.mark.parametrize('zlim', [
    ['0.4', '0.6'],
    ['0.4', '0.6', '0.8', '1.1'],
    ['0.8', '1.1', '1.6'],
    ['0.8', '0.9', '1.0', '1.1', '1.2', '1.3', '1.4', '1.5', '1.6'],
    ['0', '0.1', '0.2', '0.3'],
    ['1', '2', '3'],             # integers
    ['0.40', '0.60', '0.800'],   # trailing zeros
    ['.4', '.6'],                # no leading zero
])
def test_increasing_edges_match_old(zlim):
    assert resolve_zlims(zlim, 'LRG') == old_resolve_zlims(zlim, 'LRG')


@pytest.mark.parametrize('seed', range(50))
def test_random_increasing_edges_match_old(seed):
    rng = random.Random(seed)
    edges = sorted(rng.sample(range(0, 400), rng.randint(2, 12)))
    zlim = ['{:.2f}'.format(edge / 100) for edge in edges]
    assert resolve_zlims(zlim, 'LRG') == old_resolve_zlims(zlim, 'LRG')


def test_number_without_dot_or_colon_still_treated_as_named_option_like_old():
    # unchanged quirk: a non-integer token without dots or colons is passed to get_zlims as an option
    assert resolve_zlims(['1e-3'], 'LRG') == old_resolve_zlims(['1e-3'], 'LRG')


# ---------------------------------------------------------------- intentional changes from old behaviour

def test_lone_edge_now_errors():
    assert old_resolve_zlims(['0.4'], 'LRG')[0] == []  # used to run nothing, silently
    with pytest.raises(ValueError, match='lone redshift edge'):
        resolve_zlims(['0.4'], 'LRG')


def test_decreasing_edges_now_start_new_runs():
    # used to produce backwards bins such as (0.8, 0.4)
    assert old_resolve_zlims(['0.4', '0.8', '0.4', '0.6'], 'LRG')[0] == [(0.4, 0.8), (0.8, 0.4), (0.4, 0.6)]
    assert resolve_zlims(['0.4', '0.8', '0.4', '0.6'], 'LRG')[0] == [(0.4, 0.8), (0.4, 0.6)]


@pytest.mark.parametrize('zlim', [['-0.1'], ['0.4:abc'], ['0.4abc'], ['0.4;0.6'], ['0.4,0.6']])
def test_first_token_with_dot_or_colon_no_longer_treated_as_named_option(zlim):
    # used to silently become an option and run the tracer's default bins
    assert old_resolve_zlims(zlim, 'LRG') == (old_resolve_zlims(None, 'LRG')[0], zlim[0])
    with pytest.raises(ValueError):
        resolve_zlims(zlim, 'LRG')


def test_repeated_edge_no_longer_gives_empty_bin():
    assert old_resolve_zlims(['0.4', '0.6', '0.6', '0.8'], 'LRG')[0] == [(0.4, 0.6), (0.6, 0.6), (0.6, 0.8)]
    assert resolve_zlims(['0.4', '0.6', '0.6', '0.8'], 'LRG')[0] == [(0.4, 0.6), (0.6, 0.8)]


# ---------------------------------------------------------------- new syntax

@pytest.mark.parametrize('zlim, expected', [
    # explicit, overlapping ranges
    (['0:0.1', '0.1:0.2', '0.2:0.3', '0.1:0.3'], [(0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.1, 0.3)]),
    # edges followed by a range
    (['0', '0.1', '0.2', '0.3', '0.1:0.3'], [(0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.1, 0.3)]),
    # range first, then edges
    (['0.1:0.3', '0', '0.1', '0.2', '0.3'], [(0.1, 0.3), (0, 0.1), (0.1, 0.2), (0.2, 0.3)]),
    # non-increasing edge starts a new run
    (['0', '0.1', '0.2', '0.3', '0.1', '0.3'], [(0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.1, 0.3)]),
    (['0', '0.1', '0.2', '0.1', '0.3'], [(0, 0.1), (0.1, 0.2), (0.1, 0.3)]),
    # a range token splits runs of edges: no (0.6, 0.8) bin here
    (['0.4', '0.6', '0.4:1.1', '0.8', '1.1'], [(0.4, 0.6), (0.4, 1.1), (0.8, 1.1)]),
    # full range plus sub-bins, the common use case
    (['0.4', '0.6', '0.8', '1.1', '0.4:1.1'], [(0.4, 0.6), (0.6, 0.8), (0.8, 1.1), (0.4, 1.1)]),
    # single range
    (['0.8:2.1'], [(0.8, 2.1)]),
    # duplicates removed, first occurrence order kept
    (['0:0.1', '0:0.1'], [(0, 0.1)]),
    (['0', '0.1', '0.2', '0:0.1'], [(0, 0.1), (0.1, 0.2)]),
])
def test_new_syntax(zlim, expected):
    zlims, option = resolve_zlims(zlim, 'LRG')
    assert zlims == expected
    assert option is None
    assert all(isinstance(z, float) for zlim in zlims for z in zlim)  # used in output file names


@pytest.mark.parametrize('zlim, match', [
    (['0.3:0.1'], 'zmin < zmax'),
    (['0.1:0.1'], 'zmin < zmax'),
    (['0:1:2'], 'form zmin:zmax'),
    (['0.4', '0.3', '0.2'], 'lone redshift edge'),
    (['0.4', '0.6', '0.5'], 'lone redshift edge'),
    (['0.4', '0.6:0.8'], 'lone redshift edge'),
    (['0.4:0.6', '0.8'], 'lone redshift edge'),
])
def test_invalid_input_errors(zlim, match):
    with pytest.raises(ValueError, match=match):
        resolve_zlims(zlim, 'LRG')


@pytest.mark.parametrize('zlim', [['0.4:abc'], ['0.4', 'abc'], ['0.4', '0.6:abc'], ['1', 'highz']])
def test_non_numbers_error(zlim):
    with pytest.raises(ValueError):
        resolve_zlims(zlim, 'LRG')
