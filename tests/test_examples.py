# -*- coding: utf-8 -*-
"""Run the example scripts up to the point where they would submit a process.

No SIESTA is needed: the codes are placeholders, ``aiida.engine.submit`` only builds and validates the
process, and the plugin examples run with ``--dont-send``. This catches examples broken by API changes in
AiiDA, sisl or the plugin itself.
"""
import pathlib
import runpy
import shutil
import sys

import pytest

import aiida_siesta

EXAMPLES = pathlib.Path(aiida_siesta.__file__).parent / 'examples'
LUA_PATH = '/nonexistent/flos/?.lua;'

# Examples that cannot run here, with the reason.
SKIP = {
    'example_restart.py': 'needs the pk of a finished calculation',
    'example_protocols.py': 'needs the PseudoDojo family (network download)',
    'example_protocols_stm.py': 'needs the PseudoDojo family (network download)',
    'example_family_and_ghost.py': 'needs the PseudoDojo family (network download)',
}


def _names(folder):
    return sorted(path.name for path in (EXAMPLES / folder).glob('example_*.py'))


def _param(name):
    marks = [pytest.mark.skip(reason=SKIP[name])] if name in SKIP else []
    return pytest.param(name, marks=marks)


@pytest.fixture(scope='module')
def examples_copy(tmp_path_factory):
    """Copy of the examples folder, so that ``--dont-send`` leaves nothing in the source tree."""
    target = tmp_path_factory.mktemp('examples') / 'examples'
    shutil.copytree(EXAMPLES, target, ignore=shutil.ignore_patterns('__pycache__', 'submit_test'))
    return target


@pytest.fixture
def launched(aiida_profile_clean, aiida_localhost, monkeypatch):
    """Set up codes and the ``psf_family``, and replace ``submit``; return the list of process nodes built."""
    from aiida import orm
    import aiida.engine
    from aiida.manage import get_manager
    from aiida_pseudo.data.pseudo import PsfData
    from aiida_pseudo.groups.family import PseudoPotentialFamily

    for label, plugin in (('siesta', 'siesta.siesta'), ('plstm', 'siesta.stm')):
        orm.InstalledCode(
            label=label, computer=aiida_localhost, filepath_executable='/bin/true', default_calc_job_plugin=plugin
        ).store()
    PseudoPotentialFamily.create_from_folder(EXAMPLES / 'fixtures' / 'sample_psf', 'psf_family', pseudo_type=PsfData)

    nodes = []

    def fake_submit(process, inputs=None, **kwargs):
        """Instantiate the process, which validates its inputs, but do not schedule it."""
        instance = get_manager().get_runner().instantiate_process(process, **(inputs or {}), **kwargs)
        nodes.append(instance.node)
        return instance.node

    monkeypatch.setattr(aiida.engine, 'submit', fake_submit)
    return nodes


def _run_example(folder, name, args, monkeypatch):
    """Run an example as ``verdi run`` would, from its own folder."""
    monkeypatch.chdir(folder)
    monkeypatch.setattr(sys, 'argv', [name] + args)
    runpy.run_path(name, run_name='__main__')


@pytest.mark.parametrize('name', [_param(name) for name in _names('workflows')])
def test_workflow_example(launched, examples_copy, name, monkeypatch):
    """A workflow example builds a valid work chain."""
    args = ['siesta@localhost']
    if 'stm' in name:
        args.append('plstm@localhost')
    if 'neb' in name:
        args.append(LUA_PATH)
    _run_example(examples_copy / 'workflows', name, args, monkeypatch)
    assert launched


@pytest.mark.parametrize('name', [_param(name) for name in _names('plugins/siesta')])
def test_siesta_plugin_example(launched, examples_copy, name, monkeypatch):
    """A SiestaCalculation example completes a dry run (``--dont-send``)."""
    args = ['--dont-send', 'siesta@localhost']
    if 'lua' in name or 'neb' in name:
        args.append(LUA_PATH)
    _run_example(examples_copy / 'plugins' / 'siesta', name, args, monkeypatch)


@pytest.mark.parametrize('folder', ['plugins/stm', 'workflows'])
@pytest.mark.parametrize('arrays', [('STM',), ('STM_q', 'STM_sx', 'STM_sy', 'STM_sz')])
def test_get_stm_image(aiida_profile_clean, examples_copy, folder, arrays, tmp_path, monkeypatch):
    """``get_stm_image.py`` saves the plot of an ``stm_array`` (collinear and non-collinear) to a file."""
    pytest.importorskip('matplotlib')
    from aiida import orm
    import numpy as np

    monkeypatch.setenv('MPLBACKEND', 'Agg')
    grid_x, grid_y = np.meshgrid(np.linspace(0, 5, 6), np.linspace(0, 4, 5))
    node = orm.ArrayData()
    node.set_array('grid_X', grid_x)
    node.set_array('grid_Y', grid_y)
    for name in arrays:
        node.set_array(name, grid_x * grid_y)
    node.store()

    image = tmp_path / 'stm.png'
    _run_example(examples_copy / folder, 'get_stm_image.py', [str(node.pk), str(image)], monkeypatch)
    assert image.stat().st_size > 0
