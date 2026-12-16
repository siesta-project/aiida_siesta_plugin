# -*- coding: utf-8 -*-
from aiida import orm
from aiida.common import AttributeDict
import pytest


def test_siesta_default(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, generate_basis, data_regression):
    """
    Test a parser of a siesta calculation.
    The output is created by running a dead simple SCF calculation for a silicon structure.
    We test the standard parsing of the XML file stored in the standard results node.
    No other file (time.json, MESSAGES, BASIS_ENTHALPY) is present. Therefore no error check is done,
    but the appropriate warnings are issued.
    """

    name = 'default'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()
    basis=generate_basis().get_dict()
    basis["floating_sites"] = [{"name":'Si_bond',"symbols":'Si',"position": ( 0.125, 0.125, 0.125)}]

    inputs = AttributeDict({
        'structure': structure,
        'basis' : orm.Dict(dict=basis)
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert calcfunction.is_finished_ok
    assert calcfunction.exit_message is None
    assert not orm.Log.collection.get_logs_for(node)
    assert 'forces_and_stress' in results
    assert 'output_parameters' in results
    assert 'output_structure' in results
    assert 'ion_files' in results
    assert 'Si' in results['ion_files']
    assert 'Si_bond' in results['ion_files']

    data_regression.check({
        'forces_and_stress': results['forces_and_stress'].base.attributes.all,
        'output_parameters': results['output_parameters'].get_dict()
    })



def test_siesta_no_ion(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_basis, generate_structure, generate_ion_data, data_regression):
    """
    Test a parser of a siesta calculation, but the .ion.xml are not found
    """

    name = 'no_ion'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()
    basis=generate_basis().get_dict()
    basis["floating_sites"] = [{"name":'Si_bond',"symbols":'Si',"position": ( 0.125, 0.125, 0.125)}]

    inputs = AttributeDict({
        'structure': structure,
        'basis' : orm.Dict(dict=basis)
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert calcfunction.is_finished_ok
    assert calcfunction.exit_message is None
    log = orm.Log.collection.get_logs_for(node)
    assert len(log) == 3
    sum_strings = log[0].message + log[1].message + log[2].message
    assert "no ion file retrieved for Si_bond" in sum_strings
    assert "no ion file retrieved for Si" in sum_strings

    #However the warning should not be present if ions are in input
    inputs["ions"] =  {"Si_bond":generate_ion_data("Si")}
    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)
    log = orm.Log.collection.get_logs_for(node)
    assert len(log) == 0


# As it is implemented now, there is no point to test also the case bandslines as
# I assert the attributes of bands, not the actual array!
def test_siesta_bandspoints(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, data_regression):
    """
    Test parsing of bands in a siesta calculation when the bandspoints option is set in the submission file.
    Also the time.json, MESSAGES and BASIS_ENTHALPY files are added, therefore their parsing is tested as well. The MESSAGES
    file is the standard containing only "INFO: Job completed".
    """

    name = 'bandspoints'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()
    bandskpoints = orm.KpointsData()
    kpp = [(0.500,  0.250, 0.750), (0.500,  0.500, 0.500), (0., 0., 0.)]
    bandskpoints.set_cell(structure.cell, structure.pbc)
    bandskpoints.set_kpoints(kpp)

    inputs = AttributeDict({
        'structure': structure,
        'bandskpoints': bandskpoints
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert calcfunction.is_finished_ok
    assert calcfunction.exit_message is None
    assert not orm.Log.collection.get_logs_for(node)
    assert 'forces_and_stress' in results
    assert 'output_parameters' in results
    assert 'output_structure' in results
    assert 'bands' in results

    data_regression.check({
        'forces_and_stress': results['forces_and_stress'].base.attributes.all,
        'output_parameters': results['output_parameters'].get_dict(),
        'bands': results['bands'].base.attributes.all
    })


def test_siesta_optical(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, data_regression):
    """
    Test parsing of eps2 in a siesta calculation when the bandspoints option is set in the submission file.
    """

    name = 'optical'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()

    optical = {
        "optical-calculation" : True,
        "optical-broaden": "0.5 eV",
        "optical-polarization-type": "polarized",
        "%block optical-vector": "\n 1.0 0.0 0.0 \n%endblock optical-vector",
        "%block optical-mesh": "\n 3 3 3 \n%endblock optical-mesh"
    }

    inputs = AttributeDict({
        'structure': structure,
        'optical': orm.Dict(dict=optical)
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    #assert calcfunction.is_finished_ok
    assert calcfunction.exit_message is None
    assert not orm.Log.collection.get_logs_for(node)
    assert 'forces_and_stress' in results
    assert 'output_parameters' in results
    assert 'output_structure' in results
    assert 'optical_eps2' in results

    #data_regression.check({
    #    'forces_and_stress': results['forces_and_stress'].base.attributes.all,
    #    'output_parameters': results['output_parameters'].get_dict(),
    #    'bands': results['bands'].base.attributes.all
    #})


def test_siesta_empty_messages(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, data_regression):
    """
    An empty MESSAGES file is parsed. The parser goes through all the error checks but no
    recognizable error is detected. Therefore the calculation finishes with UNEXPECTED_TERMINATION
    error. However all the outputs are returned because we assume the .xml file was produced
    sucessfully. This example mimics the sitiuation when the calculation is interupted just before
    its completition (maybe externally).
    The file time.json is not present at this time.
    """

    name = 'empty_messages'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()

    inputs = AttributeDict({
        'structure': structure
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert not calcfunction.is_finished_ok
    assert calcfunction.exit_message == 'Statement "Job completed" not detected, unknown error'
    logs = orm.Log.collection.get_logs_for(node)[0]
    assert "Job completed" in logs.message
    assert 'forces_and_stress' in results
    assert 'output_parameters' in results
    assert 'output_structure' in results

    data_regression.check({
        'forces_and_stress': results['forces_and_stress'].base.attributes.all,
        'output_parameters': results['output_parameters'].get_dict()
    })


def test_siesta_no_scf_conv(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, data_regression):
    """
    Test a parser in the situation when siesta stops with "SCF_NOT_CONV" situation. It is produced with
    modern versions of the code that return "FATAL" in this case (unless scf-must-converge F) is set by the
    user. An output_parameters node is always produced.
    The file time.json is present at this time.
    """

    name = 'no_scf_conv'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()

    inputs = AttributeDict({
        'structure': structure
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert not calcfunction.is_finished_ok
    assert calcfunction.exit_message == 'Calculation did not reach scf convergence!'
    logs = orm.Log.collection.get_logs_for(node)
    for log in logs:
        if "SCF_NOT_CONV" in log.message:
            mylog=log
    assert "SCF_NOT_CONV" in mylog.message
    assert 'output_parameters' in results

    data_regression.check({'output_parameters': results['output_parameters'].get_dict()})



def test_siesta_no_geom_conv(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, data_regression):
    """
    Test a parser in the situation when siesta stops with "GEOM_NOT_CONV" situation. It is produced with
    modern versions of the code that return "FATAL" in this case (unless scf-must-converge F) is set by the
    user. An output_parameters node is always produced.
    The file time.json is present at this time.
    """

    name = 'no_geom_conv'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()

    inputs = AttributeDict({
        'structure': structure
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert not calcfunction.is_finished_ok
    assert calcfunction.exit_message == 'Calculation did not reach geometry convergence!'
    logs = orm.Log.collection.get_logs_for(node)
    for log in logs:
        if "GEOM_NOT_CONV" in log.message:
            mylog=log
    assert "GEOM_NOT_CONV" in mylog.message
    assert 'output_parameters' in results
    assert 'output_structure' in results

    data_regression.check({
        'output_structure': results['output_structure'].base.attributes.all,
        'output_parameters': results['output_parameters'].get_dict()
        })


def test_siesta_no_geom_conv_bad_xml(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, fixture_retrieved_temporary_folder, data_regression):
    """
    Test a parser in the situation when siesta stops with "GEOM_NOT_CONV" situation and the xml file
    has gotten corrupted. It is produced with modern versions of the code that return "FATAL" in this case
    (unless scf-must-converge F) is set by the user. An output_parameters node is always produced.
    The file time.json is present at this time.
    """

    name = 'no_geom_conv_bad_xml'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()

    inputs = AttributeDict({
        'structure': structure
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    retrieved_temporary_folder = fixture_retrieved_temporary_folder(entry_point_calc_job)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False, retrieved_temporary_folder=retrieved_temporary_folder)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert not calcfunction.is_finished_ok
    assert calcfunction.exit_message == 'Calculation did not reach geometry convergence!'
    logs = orm.Log.collection.get_logs_for(node)
    for log in logs:
        if "GEOM_NOT_CONV" in log.message:
            mylog=log
    assert "GEOM_NOT_CONV" in mylog.message
    assert 'output_parameters' in results
    assert 'output_structure' in results

    data_regression.check({
        'output_structure': results['output_structure'].base.attributes.all,
        'output_parameters': results['output_parameters'].get_dict()
        })



def test_siesta_no_geom_conv_bad_xml_no_temporary_folder(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure):
    """
    As `test_siesta_no_geom_conv_bad_xml`, but without a retrieved temporary folder, as when re-parsing a
    calculation that was run without `retrieve_temporary_list`. The parser must not fail: the output
    structure is the input structure.
    """

    name = 'no_geom_conv_bad_xml'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()

    inputs = AttributeDict({
        'structure': structure
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert calcfunction.exit_message == 'Calculation did not reach geometry convergence!'
    assert 'output_parameters' in results
    assert results['output_structure'].cell == structure.cell
    assert [site.position for site in results['output_structure'].sites] == [site.position for site in structure.sites]

def test_siesta_bands_error(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, data_regression):
    """
    Test parsing of bands in a situation when the bands file is truncated.
    Also the time.json and MESSAGES file are added, therefore their parsing is tested as well. The MESSAGES
    file is the standard containing only "INFO: Job completed".
    """

    name = 'bands_error'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()
    bandskpoints = orm.KpointsData()
    kpp = [(0.500,  0.250, 0.750), (0.500,  0.500, 0.500), (0., 0., 0.)]
    bandskpoints.set_cell(structure.cell, structure.pbc)
    bandskpoints.set_kpoints(kpp)

    inputs = AttributeDict({
        'structure': structure,
        'bandskpoints': bandskpoints
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert not calcfunction.is_finished_ok
    assert calcfunction.exit_message == 'Failure while parsing the bands file'
    assert 'output_parameters' in results
    assert 'output_structure' in results


def test_basis_entalpies(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, data_regression):
    """
    Test the parsing of the BASIS_ENTHALPY and BASIS_HARRIS_ENTHALPY files.
    """

    name = 'basis_enthalpies'

    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()

    inputs = AttributeDict({
        'structure': structure
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert not calcfunction.is_finished_ok

    assert calcfunction.exit_message == 'Statement "Job completed" not detected, unknown error'
    logs = orm.Log.collection.get_logs_for(node)[0]
    assert "Job completed" in logs.message
    assert 'forces_and_stress' in results
    assert 'output_parameters' in results
    assert 'output_structure' in results

    data_regression.check({
        'forces_and_stress': results['forces_and_stress'].base.attributes.all,
        'output_parameters': results['output_parameters'].get_dict()
    })


def test_siesta_optical_error(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, data_regression):
    """
    Test parsing of eps2 in a siesta calculation when the bandspoints option is set in the submission file.
    """

    name = 'optical_error'
    entry_point_calc_job = 'siesta.siesta'
    entry_point_parser = 'siesta.parser'

    structure=generate_structure()

    optical = {
        "optical-calculation" : True,
        "optical-broaden": "0.5 eV",
        "optical-polarization-type": "polarized",
        "%block optical-vector": "\n 1.0 0.0 0.0 \n%endblock optical-vector",
        "%block optical-mesh": "\n 3 3 3 \n%endblock optical-mesh"
    }

    inputs = AttributeDict({
        'structure': structure,
        'optical': orm.Dict(dict=optical)
    })

    attributes=AttributeDict({'input_filename':'aiida.fdf', 'output_filename':'aiida.out', 'prefix':'aiida'})

    node = generate_calc_job_node(entry_point_calc_job, fixture_localhost, name, inputs, attributes)
    parser = generate_parser(entry_point_parser)
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert not calcfunction.is_finished_ok
    assert calcfunction.exit_message == 'Optical calculation requested, but file is not present'
    assert 'forces_and_stress' in results
    assert 'output_parameters' in results
    assert 'output_structure' in results
    assert 'optical_eps2' not in results


def _folder_with_out(text):
    """Return a FolderData holding `aiida.out` with the given content."""
    import io
    folder = orm.FolderData()
    folder.base.repository.put_object_from_filelike(io.BytesIO(text.encode()), 'aiida.out')
    return folder


def test_get_min_split(aiida_profile):
    """`get_min_split` reads the minimum split_norm from SIESTA's warning, ignoring the basis listing."""
    from aiida_siesta.parsers.siesta import get_min_split

    out = (
        "     split_norm                  0.1500000000\n"
        "WARNING: Minimum split_norm parameter:  0.28311. Will not be able to generate "
        "orbital with split_norm =  0.15000\n"
        "Stopping Program from Node:    0\n"
    )
    assert get_min_split(_folder_with_out(out), 'aiida.out') == pytest.approx(0.28311)
    assert get_min_split(_folder_with_out("     split_norm   0.15\n"), 'aiida.out') is None


def test_is_polarization_problem(aiida_profile):
    """`is_polarization_problem` finds SIESTA's polarization message in the output."""
    from aiida_siesta.parsers.siesta import is_polarization_problem

    out = "POLARIZATION: Iteration to find the polarization does not converge.\n"
    assert is_polarization_problem(_folder_with_out(out), 'aiida.out')
    assert not is_polarization_problem(_folder_with_out("siesta: Final energy\n"), 'aiida.out')


@pytest.mark.parametrize('name', ['out_of_time_geom', 'out_of_time_scf'])
def test_siesta_out_of_time(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure, name):
    """
    SIESTA stopped at `maxwalltime` ("FATAL: OUT_OF_TIME"), at the end of a geometry step or during an SCF
    cycle. The MESSAGES files are from SIESTA 5.4.2. A GEOM_NOT_CONV or SCF_NOT_CONV warning comes first in
    MESSAGES, but the exit code is OUT_OF_TIME.
    """
    from aiida_siesta.calculations.siesta import SiestaCalculation

    inputs = AttributeDict({'structure': generate_structure()})
    attributes = AttributeDict({'input_filename': 'aiida.fdf', 'output_filename': 'aiida.out', 'prefix': 'aiida'})

    node = generate_calc_job_node('siesta.siesta', fixture_localhost, name, inputs, attributes)
    parser = generate_parser('siesta.parser')
    results, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.is_finished
    assert calcfunction.exception is None
    assert calcfunction.exit_status == SiestaCalculation.exit_codes.OUT_OF_TIME.status
    assert 'output_parameters' in results
    # Only the geometry fixture comes from a relaxation.
    assert ('output_structure' in results) == (name == 'out_of_time_geom')


def test_siesta_unknown_fatal(aiida_profile, fixture_localhost, generate_calc_job_node,
    generate_parser, generate_structure):
    """
    SIESTA stopped with a FATAL error that the parser does not know. The exit message (350) quotes it.
    The MESSAGES file is from SIESTA 5.4.2 with an invalid `MD.TypeOfRun`.
    """
    inputs = AttributeDict({'structure': generate_structure()})
    attributes = AttributeDict({'input_filename': 'aiida.fdf', 'output_filename': 'aiida.out', 'prefix': 'aiida'})

    node = generate_calc_job_node('siesta.siesta', fixture_localhost, 'unknown_fatal', inputs, attributes)
    parser = generate_parser('siesta.parser')
    _, calcfunction = parser.parse_from_node(node, store_provenance=False)

    assert calcfunction.exit_status == 350
    assert calcfunction.exit_message == (
        'Statement "Job completed" not detected, SIESTA error: '
        'FATAL: Invalid Option selected - value of MD.TypeOfRun not recognised'
    )
