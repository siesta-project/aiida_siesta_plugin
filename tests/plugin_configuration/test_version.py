# -*- coding: utf-8 -*-
def test_version():
    """The parsers and the docs take their version from `aiida_siesta.__version__`."""
    import pathlib
    import runpy

    import aiida_siesta
    from aiida_siesta.parsers.siesta import SiestaParser
    assert SiestaParser._version == aiida_siesta.__version__

    from aiida_siesta.parsers.stm import STMParser
    assert STMParser._version == aiida_siesta.__version__

    conf = runpy.run_path(str(pathlib.Path(aiida_siesta.__file__).parent / 'docs' / 'conf.py'))
    assert conf['release'] == aiida_siesta.__version__
    assert aiida_siesta.__version__.startswith(conf['version'])
