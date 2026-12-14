AiiDA Siesta plugins and workflows
==================================

A plugin to interface the `Siesta DFT code <https://siesta-project.org/siesta/>`_
to the `AiiDA system <http://www.aiida.net/>`_.

Documentation can be found in:

http://aiida-siesta-plugin.readthedocs.io

Installation
------------

Version 2.1 needs Python 3.10 or later and ``aiida-core`` 2.6 or later (but older than 3.0)::

    pip install aiida-siesta

Projects that need older versions of Python or ``aiida-core`` can keep using
``pip install 'aiida-siesta==2.0.0'``.

To start from scratch, ``verdi presto`` creates an AiiDA profile that needs no services
(SQLite storage; with ``aiida-core`` 2.9 or later, also a broker for the daemon) and sets up the
local machine as the computer ``localhost``. Then set up a Siesta executable as a code::

    verdi presto
    verdi code create core.code.installed --label siesta --computer localhost \
        --filepath-executable /path/to/siesta --default-calc-job-plugin siesta.siesta

See the `installation instructions <https://aiida-siesta-plugin.readthedocs.io/en/latest/installation.html>`_
for details, including pseudopotential families and what changes with ``aiida-core`` 2.6 to 2.8.

Running the tests
-----------------

From the top-level folder of a clone of the repository::

    pip install -e .[tests]
    pytest tests

The tests need neither services (PostgreSQL, RabbitMQ) nor a Siesta executable:
they use a temporary AiiDA profile with SQLite storage, and stored output of Siesta runs.

If you use this package in your research, please consider citing J. Chem. Phys. **152**, 204108 (2020)
(https://doi.org/10.1063/5.0005077) and the relevant `aiida-core <https://github.com/aiidateam/aiida-core>`_
papers.


Acknowledgements
----------------

This work is supported by the `MaX
European Centre of Excellence <http://www.max-centre.eu/>`_ funded by
the Horizon 2020 INFRAEDI-2018-1 program, Grant No. 824143, by the
`INTERSECT <https://intersect-project.eu/>`_  (Interoperable material-to-device simulation box for
disruptive electronics) project, funded by Horizon 2020 under grant
agreement No 814487, and by the Spanish MINECO (projects
FIS2012-37549-C05-05 and FIS2015-64886-C5-4-P).
We thank the AiiDA team, who are also supported by the
`MARVEL National Centre for Competency in Research <http://nccr-marvel.ch>`_
funded by the `Swiss National Science Foundation <http://www.snf.ch/en>`_
