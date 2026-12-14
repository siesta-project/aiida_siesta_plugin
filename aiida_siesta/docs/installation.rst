Installation and dependences
++++++++++++++++++++++++++++

Requirements
------------

``aiida-siesta`` 2.1 needs Python 3.10 or later and ``aiida-core`` 2.6 or later (but older than 3.0).
Projects that depend on older versions of Python or ``aiida-core`` can keep using version 2.0.0::

    pip install 'aiida-siesta==2.0.0'

Besides ``aiida-core``, the package depends on ``aiida-pseudo`` (pseudopotential families),
``aiida-optimize`` (basis-set optimization) and ``sisl`` (https://github.com/zerothi/sisl), which is used
to manage basis orbitals. ``pip`` installs all of them.

Installing the package
----------------------

It is a good idea to create and activate a new Python virtual environment first.
The latest release is installed with::

    pip install aiida-siesta

In that case, read the "stable" version of this documentation, not "latest".

For the most recent features, clone the GitHub repository
(https://github.com/siesta-project/aiida_siesta_plugin) and install
from the top-level folder of the clone with::

    pip install -e .

Both commands install a suitable version of ``aiida-core`` if it is not installed yet.
The plugins are found through Python entry points: no extra command is needed after the
installation, but restart the daemon if one was running (``verdi daemon restart``).

Setting up AiiDA
----------------

With a fresh install of ``aiida-core``, the quickest way to start is::

    verdi presto

It creates a profile that stores its data in SQLite, needs no PostgreSQL server, and also
sets up the local machine as the computer ``localhost``.
For the message broker, which the daemon needs to run processes in the background (``submit``):

* with ``aiida-core`` 2.9 or later, ``verdi presto`` uses RabbitMQ if it finds it running, and otherwise
  the ZeroMQ broker, which needs no external service. ``verdi daemon start`` then works out of the box;
* with ``aiida-core`` 2.6 to 2.8, if RabbitMQ is not running, the profile has no broker. Calculations
  and workflows can still be run in the current Python interpreter with ``run``, but not submitted to the
  daemon with ``submit``. Most of the examples in ``aiida_siesta/examples`` use ``submit``.

For a production setup (PostgreSQL, RabbitMQ, remote computers), follow the `AiiDA documentation`_.

Next, set up the Siesta executable as an AiiDA code. For example, for an executable on the
local machine::

    verdi code create core.code.installed --label siesta --computer localhost \
        --filepath-executable /path/to/siesta --default-calc-job-plugin siesta.siesta

The code is then available as ``siesta@localhost``. If Siesta was compiled with MPI, set the
``mpirun`` command of the computer accordingly (``verdi computer setup`` or the ``mpirun_command``
of an existing computer).

Several examples and workflows take pseudopotentials from a family. Families are managed with
``aiida-pseudo``, for instance::

    aiida-pseudo install family /path/to/folder/with/psf/files FAMILY_NAME -P pseudo.psf
    aiida-pseudo install pseudo-dojo -v 0.4 -x PBE -r SR -p standard -f psml

For developers
--------------

This plugin is open-source and contributions are welcome. Before starting the development, the following
steps are suggested:

* After cloning from GitHub, install with ``pip install -e .[dev]``. This installs the tools for testing
  and the `pre-commit`_ framework.
* Install the pre-commit hooks with ``pre-commit install``. The hooks check and format the code
  when committing, and stop the commit if the required standards are not met.
  ``pre-commit run --all-files`` runs them on the whole package.
* Run the tests from the top-level folder with::

      pytest tests

  The tests need no services and no Siesta executable: they create a temporary AiiDA profile with
  SQLite storage and no broker (``aiida.tools.pytest_fixtures``), and use the stored output of
  real Siesta runs. Ideally, write tests for any new part.

.. _AiiDA documentation: https://aiida.readthedocs.io/projects/aiida-core/en/stable/
.. _pre-commit: https://pre-commit.com/#install
