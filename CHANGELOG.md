# Changelog

## v2.1.0 (2026-12-14)

Version compatible with aiida-core>=2.6.0,<3.0.0 and Python>=3.10.
Projects that need older versions of aiida-core or Python can keep using v2.0.0
(pin `aiida-siesta==2.0.0`).

### Improvements
- Support for aiida-core up to 2.9, including profiles created with `verdi presto`
  (SQLite storage, no PostgreSQL or RabbitMQ needed).
- Added a flag in the `lua` input namespace to control whether `MD.TypeOfRun` is set to Lua.
- The `code` inputs of `SiestaCalculation` and `STMCalculation`, and `stm_code` of `SiestaSTMWorkChain`,
  accept any AiiDA code (`AbstractCode`: installed, portable or containerized), not only the legacy `Code`.
- The parser returns exit codes instead of raising exceptions when the output files cannot be parsed:
  455 (`XML_PARSE_FAIL`) and 456 (`OUT_PARSE_FAIL`). These and 350 (`UNEXPECTED_TERMINATION`) mark the
  calculation as invalid for caching. If the XML file is corrupted, the final structure is read from the
  `.XV` file, which is now retrieved as a temporary file (#132, A. Kole).
- New exit code 457 (`OUT_OF_TIME`): SIESTA stopped because it reached the time limit, which the plugin
  passes to it from `max_wallclock_seconds`. Before, such runs ended with 450 or 451, from the SCF or
  geometry warning that SIESTA writes first. `SiestaBaseWorkChain` restarts them from where they stopped,
  as before, and now says why.
- When SIESTA stops with an error the parser does not know (exit code 350, `UNEXPECTED_TERMINATION`),
  the exit message now quotes SIESTA's `FATAL` lines.
- `SiestaBaseNEBWorkChain` reports the exit status and message of a failed NEB calculation.
- seekpath 2.x is allowed (`seekpath>=1.9.3,<3`). It gives the same k-point paths as 1.9.x and avoids
  the deprecation warnings of seekpath 1.9.x with current spglib.

### Changes
- Calculations without a `parent_calc_folder` now write `DM.UseSaveDM F` explicitly: SIESTA 5 reads a
  saved density matrix by default, which could pick up a stale `.DM` file (#131, A. Kole).
- The basis-set and optical sections of the fdf input file and the Lua `config.lua` file
  are now written in sorted key order, as the main parameters already were. Before, their
  order depended on the AiiDA storage backend.
- The documentation now states the supported SIESTA versions in one place, shared by all the plugin
  and workflow pages: tested with SIESTA 5.4.2; older versions not tested again for this release.

### Fixes
- `IonData.get_orbitals` (and therefore `PaoManager.set_from_ion` and the basis-optimization
  tools) works again with current sisl, which renamed `AtomicOrbital.Z` to `zeta`.
- `IonData.get_orbitals` now keeps the cutoff radii stored in the ion file. Before, sisl
  re-estimated them from the tail of the radial functions, which gave radii up to a few
  percent smaller (e.g. 3.999 instead of 4.053 Ang for the Si 3d polarization orbital).
- `IonData.get_orbitals` no longer writes, and then deletes, a `tmp.ion.xml` file in the current
  working directory, which overwrote any file of that name and failed in read-only directories.
- The parser recognises again a too small `split_norm` (exit code 449, `SPLIT_NORM`) and basis
  polarization problems (448, `BASIS_POLARIZ`): it read the output file as bytes and failed with a
  `TypeError`, so `SiestaBaseWorkChain` could not apply its handlers for these errors. The minimum
  `split_norm` is now read from SIESTA's "Minimum split_norm parameter" warning only.
- `BasisOptimizationWorkChain` stops with exit code 200 (or 202 for the extra run) when the chosen
  calculation has no `ion_files` output, instead of failing later with a `NameError`.
- An unknown `iterate_mode` of the iterators raises a `ValueError` naming the allowed values, instead
  of an `UnboundLocalError`.

### Documentation and examples
- Examples and docs use current AiiDA calls (`load_group`, `load_code`, `Dict` item access,
  `node.base.attributes`) instead of APIs deprecated in aiida-core 2.x, and `aiida-pseudo install family`
  instead of the removed `verdi data psf uploadfamily`. `example_psf_family.py` no longer fails
  with a `NameError` (`Group` was not imported).
- The examples READMEs and the docs say to run the examples from their own folder: `runaiida`
  passes a script only its file name, so the relative paths to the input files fail elsewhere.
- New installation and testing instructions in the README and the docs: requirements, `verdi presto`
  (with and without a broker), setting up the Siesta code, and running the tests without services.
  The obsolete `reentry scan` step was removed.
- The examples import every AiiDA name they use (`load_node`, `NotExistent`, `Int`, `Float`, `Str`)
  instead of relying on the names that `verdi run` provides, catch only the expected errors instead
  of using bare `except:`, and print their usage errors correctly (`print >> sys.stderr` and
  `print(..., sys.stderr)` were left from Python 2).
- `example_convergence.py`, `example_iterate.py` and `example_seq_converger.py` (workflows) build their
  structure with `Geometry.to.ase()`: `Geometry.toASE()` was removed in sisl 0.13, so they failed with
  an `AttributeError` with every sisl version the plugin allows.
- `get_stm_image.py` accepts the pk of an STM calculation or work chain as well as of its `stm_array`
  output, can save the plot to a file (and does so when there is no display), and says when matplotlib,
  which it needs, is missing.
- New test `tests/test_examples.py` runs the plugin examples with `--dont-send` and the workflow examples
  up to their `submit` call, without SIESTA, so CI catches examples broken by API changes.

### For developers
- Dropped support for Python 3.8 and 3.9 and for aiida-core<2.6.
- Tests use the `aiida.tools.pytest_fixtures` fixtures and no longer need PostgreSQL or RabbitMQ.
- New CI workflow: tests on Python 3.10-3.13 with the latest dependencies, plus one job with the
  oldest supported aiida-core (2.6), and a weekly scheduled run. The nightly build is removed.
- New `tests` optional dependency group; `dev` includes it plus `pre-commit`.
- pre-commit hooks updated to current versions.
- `ruff check` replaces pylint (pyflakes and pycodestyle errors, pylint errors, unused `# noqa`;
  config in `pyproject.toml`); yapf, isort, flynt and pydocstyle stay. The `[tool.pylint]` config
  and all `# pylint: disable` comments are removed.
- The version is defined only in `aiida_siesta/__init__.py`; the parsers and the docs read it from there.
  The Read the Docs configuration is updated to the current format.
- No more use of APIs deprecated in aiida-core 2.x: the plugin and its tests run without
  `AiidaDeprecationWarning`s.


## v2.0.0

Version compatible with aiida-core>=2.0.0,<3.0.0.

### Improvements
- Added support to aiida-core>=2.0.0.

### For developers
- Moved to `flit` for build and distribution of the package.


## v1.4.0

Version compatible with aiida-core>=1.3.0,<2.0.0.

### Improvements
- Introduce several workchains to help the optimization of basis sets.

### For developers
- Introduces dependences on aiida-optimize.
- It is supposed to be the last release before moving the development to 2.0.x (that will be compatible
  with aiida-core>=2.0.0 only).


## v1.3.0

Version compatible with aiida-core>=1.3.0,<2.0.0.

### Improvements
- Introduce dedicated support for optical calculations. In particular,
  dedicated inputs are created for the `SiestaCalculation` and `SiestaBaseWorkChain`.
  Moreover a `EpsilonWorkChain` workchain is created to automatically
  obtain the electronic contribution to the static dielectric constant.
- Introduce `SiestaBaseNEBWorkChain`, the core building block for the creation of workflows that enable
  the search of the Minimum Energy Pathway (MEP) connecting two local minima of the potential energy surface
  through the Nudge Elastic Band (NEB) method.

### Bug fixes
- Clarify units of stress.
- The `SiestaBaseWorkChain` now correcty handle LUA inputs.

## v1.2.0

Version compatible with aiida-core>=1.3.0,<2.0.0.
Support for python 3.6 has been dropped.

### Improvements
- Enable LUA interface to SIESTA. New inputs have been introduce to activate LUA control
  over siesta calculations.
- Access to the [sisl](https://github.com/zerothi/sisl) functionalities, since sisl is now
  dependency of this package.
- Introduction of the `IonData` data type that host the entity that in siesta terminology is called “ion”.
  An "ion" packages the set of basis orbitals and KB projectors for a given species and therefore
  can be use in substitution of the pseudo and basis inputs.
  An `IonData` node is also returned in output for each species of the calculation so to help
  the improve the tracking of used orbitals and KB projectors.
  From an `IonData` instance, the list of orbitals of the calculation can be easily accessed in the form
  of `SislAtomicOrbitals`.
- Migration to the use of the [aiida-pseudo](https://github.com/aiidateam/aiida-pseudo) package for the
  management of pseudo data types and families. The development on the the support for pseudopotentials
  types has been centralized in an external package. The use of aiida-siesta custom classes `PsmlData`
  and `PsfData` has been deprecated and will be remove in version 2.0.0.

### Bug fixes
- Fixed the atom heuristic selection of basis in the protocol system

### For developers
- Heavy refactoring to take advantage of the aiida-core validators system.
- Start reorganization of folders. Especially moved the location of the protocols
  system and of tkdict features.
- Updated dependencies of tests and pre-commits.

## v1.1.1

Version compatible with aiida-core>=1.3.0,<2.0.0.

### Improvements
- Improvement in the `BandGapWorkChain`. A new feature has been introduced:
  when no `bandskpoints` are set in input, the workchain automatically calculates the bands
  using a k-space path automatically selected by SeeK-path.
  In particular, if a molecular dynamics run was also requested (usually a relaxation),
  the dynamics is run first and the bands are calculated on a separate Siesta run. This
  allows to select the k-space path for bands automatically using the output structure.
  When the `bandskpoints` is selected in input, the behavior is the same of previous versions.
- Added an output of the `SiestaSequentialConverger` listing, if any,
  the unconverged parameters. More explicit warnings are returned when a parameter
  does not converge.
- A tutorial is now available in the documentation, covering the submission of simple siesta
  calculations, the use of protocols, the use of the iterator/converger workchains and
  a simple example on how to create custom workchains.

### Bug fixes
- A bug was reported regarding the wrong selection of the kpoints path for bands
  when a relaxation with variable cell was also requested. The energy values were correct,
  but the distance between kpoints was not corresponding to the one of the Siesta
  file ".bands". The bug is now fixed.
- The method `inputs_generator().get_inputs_dict` (available for `SiestaCalculations` and
  all the workchains in the package) had a minor bug. In case the kpoints or bandskpoints
  were not requested, the dictionary was anyway returning items for "bandskpoints"
  and "kpoints" with value "None". This has been fixed.
  The method `inputs_generator().get_filled_builder` was instead correct.
- A bug was leading to the failure of `SiestaSequentialConverger` in case one of
  the parameters to converge in the sequential process was not reaching convergence.
  It is now fixed and, in addition, an output listing the unconverged parameters has been
  added.

### For developers
- Set up a nightly built in GitHub actions that tests the plugin (run all its tests)
  against the develop branch of `aiida-core`.
- The `BandGapWorkChain` has been refactored almost entirely.
- The abstract class `SequentialConverger` has been modified to fix the bug
  of `SiestaSequentialConverger` described above.

## v1.1.0

Version compatible with aiida-core>=1.3.0,<2.0.0. Previous versions of aiida-core do not have a working `BaseRestartWorkChain`, which is the building piece of many workchain in aiida-siesta.
Support for python 2.7 and python 3.5 has been dropped.

### Improvements
- Extend the `STMCalculation` to work with modern versions of the "plstm" code. Included support for spin options.
- Improved the Siesta parser to recognize more siesta errors.
- Refactoring of the `SiestaBaseWorkChain` to make use of `BaseRestartWorkChain` from aiida-core, added a more complete errors handling.
- Substitute the bands workchain with the `BandGapWorkChain`. No parameter is assumed inside the workchian ("protocols" are moved outside).
- Change the `STMWorkChain`. No parameter is assumed inside the workchain and it has been extended to support all the modes and spins options for STM calculations.
- Introduce several new workchains: `SiestaIterator`, `SiestaConverger`, `SiestaSequentialConverger` and `EqOfStateFixedCellShape`.
- Introduce the "protocols" system, that suggests inputs for AiiDA workchains based on the structure under investigation and a "protocol" string.
- Add several examples about new features, workchains and the protocol system.
- Expanded the documentation.

### For developers
- Introduce a complete set of unitests.
- Introduced proper CI with GitHub actions, including pre-commit requirements.
- Improved the `FDFDict`: more methods and a behavior more similar to a python dictionary.
- Refactoring of `PsmlData` and `PsfData` classes to use new Group feature of aiida-core.


## v1.0.1

Version compatible with aiida-core>=1.0.0,<2.0.0

### Improvements
- `More robust SiestaBaseWorkChain`.

### For developers
- Avoid the re-setting of Siesta filepaths via spec.inp.
- Fix obsolete call and input attributes in `SiestaBaseWorkChain`.
- Remove obsolete files in several places.
- Raise exception in parser if XML file is faulty.

## v1.0.0

This version is the first release of aiida-siesta that is compatible with aiida-core 1.0.0. Previous versions of aiida-core are not compatible with this release.
