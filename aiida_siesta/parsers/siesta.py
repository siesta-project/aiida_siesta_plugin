# -*- coding: utf-8 -*-
"""
Parser for a siesta calculation.

Most of the info are parsed from the .xml file but also the .out is checked for errors.
The .ion.xml is also always parsed. The .bands and .EPSIMG are parsed if bands and
optical calculations are   requested respectively.
"""
from aiida.common import OutputParsingError, exceptions
from aiida.orm import Dict
from aiida.parsers import Parser
import numpy as np

from aiida_siesta import __version__

# See the LICENSE.txt and AUTHORS.txt files.

#####################################################
# BEGINNING OF SET OF AUXILIARY FUNCTIONS           #
# They should probably be put in a separate module  #
#####################################################


def get_timing_info(output_folder, json_name):
    """
    Parse the time.json produce by siesta.

    Need a lot of trial and error becuse the format of the file is differente
    changing the siesta version.
    """
    import json

    timing_decomp = {}
    global_time = None

    with output_folder.base.repository.open(json_name, mode='rb') as handle:
        try:
            data = json.load(handle)
        except ValueError:  # also JSONDecodeError and UnicodeDecodeError
            # The JSON file is not parseable...emit message
            return global_time, timing_decomp

    try:
        data1 = data["global_section"]["siesta"]
        global_time = data1["_time"]
        timing_decomp["siesta"] = global_time
    except KeyError:
        # wrong structure
        return global_time, timing_decomp

    try:
        data2 = data1["IterGeom"]
        timing_decomp["state_init"] = data2["state_init"]["_time"]
    except KeyError:
        pass

    try:
        timing_decomp["setup_H0"] = data2["Setup_H0"]["_time"]
    except KeyError:
        pass

    try:
        timing_decomp["nlefsm-1"] = data2["Setup_H0"]["nlefsm"]["_time"]
    except KeyError:
        pass
    try:
        timing_decomp["setup_H"] = data2["IterSCF"]["setup_H"]["_time"]
    except KeyError:
        pass
    try:
        timing_decomp["compute_DM"] = data2["IterSCF"]["compute_dm"]["_time"]
    except KeyError:
        pass
    try:
        timing_decomp["post-SCF"] = data2["PostSCF"]["_time"]
    except KeyError:
        pass
    try:
        timing_decomp["nlefsm-2"] = data2["PostSCF"]["nlefsm"]["_time"]
    except KeyError:
        pass
    try:
        timing_decomp["siesta_analysis"] = data1["siesta_analysis"]["_time"]
    except KeyError:
        pass
    try:
        timing_decomp["siesta_analysis"] = data1["Analysis"]["_time"]
    except KeyError:
        pass

    return global_time, timing_decomp


def get_eps2(output_folder, eps2_name):
    """
    Read the eps2_path files to extract an array energy vs eps2.
    """
    eps2_list = []

    with output_folder.base.repository.open(eps2_name, mode='r') as handle:
        for line in handle:
            # check if the current line starts with "#"
            if line.startswith("#"):
                pass
            else:
                e_and_eps2 = [float(i) for i in line.split()]
                eps2_list.append(e_and_eps2)

    return eps2_list


def is_polarization_problem(output_folder, out_name):
    """
    Check the presence of polarization errors.
    """
    with output_folder.base.repository.open(out_name, mode='r') as handle:
        for line in handle:
            if "POLARIZATION: Iteration to find the polarization" in line:
                return True

    return False


def get_min_split(output_folder, out_name):
    """
    Check the presence of split_norm errors in the .out.

    If present, extract the minimum split_norm parameter. If not, return None.
    """
    # SIESTA writes, before dying with "See manual for new split options":
    # "WARNING: Minimum split_norm parameter:  0.12345. Will not be able to generate ..."
    with output_folder.base.repository.open(out_name, mode='r') as handle:
        for line in handle:
            if "Minimum split_norm parameter:" in line:
                value = line.split("parameter:")[1].split()[0]
                return float(value.rstrip("."))

    return None


def get_parsed_xml_doc(output_folder, xml_name):
    """
    Check that the parsed xml is not corrupted.
    """

    from xml.dom import minidom
    from xml.parsers.expat import ExpatError

    with output_folder.base.repository.open(xml_name, mode='rb') as handle:
        try:
            xmldoc = minidom.parse(handle)
        except (EOFError, ExpatError):
            raise OutputParsingError("Faulty Xml File")

    return xmldoc


def get_dict_from_xml_doc(xmldoc):
    """
    Most important part of the parsing of the .xml file.

    The code looks for the "SCF Finalization" section (in case of relazation, the
    last of the many "SCF Finalization" sections). There is also a "Finalize"
    section in the .xml but "SCF Finalization" is preferred since it is always
    written, even if something goes wrong. For instance, during a relaxation
    that gets interrupted, "Finalize" is not present, but an "SCF Finalization"
    yes and that can be used for restart.
    """
    # List of scalar values from CML to be transferred to AiiDA
    standard_output_list = ['siesta:FreeE', 'siesta:E_KS', 'siesta:Ebs', 'siesta:E_Fermi', 'siesta:stot']

    # Scalar items
    scalar_dict = {}
    # Metadata items
    itemlist = xmldoc.getElementsByTagName('metadata')
    # Transform metagata in scalar
    for item in itemlist:
        # Maybe make sure that 'name' does not contain forbidden characters
        name = item.attributes['name'].value
        value = item.attributes['content'].value
        scalar_dict[name] = value

    # Look for "SCF Finalization" module, present if at least one scf converged
    itemlist = xmldoc.getElementsByTagName('module')
    scf_final = None
    for item in itemlist:
        if 'title' in list(item.attributes.keys()):
            # Get last scf finalization module
            if item.attributes['title'].value == "SCF Finalization":
                scf_final = item
    # In a geom_optimization run, we catch the data of last run even if the
    # geom_optimization failed

    if scf_final is not None:
        # wrapped in <property> elements with a <scalar> child
        props = scf_final.getElementsByTagName('property')
        for prop in props:
            if 'dictRef' in list(prop.attributes.keys()):
                name = prop.attributes['dictRef'].value
                if name in standard_output_list:
                    data = prop.getElementsByTagName('scalar')[0]
                    value = data.childNodes[0].nodeValue
                    units = data.attributes['units'].value
                    loc_colon = units.find(':')
                    unit_name = units[loc_colon + 1:]
                    loc_colon = name.find(':')
                    reduced_name = name[loc_colon + 1:]
                    # Put units in separate entries, as in QE
                    # Use numbers (floats) instead of strings
                    scalar_dict[reduced_name] = float(value)
                    scalar_dict[reduced_name + "_units"] = unit_name

    #Detect if it was a geometry optimization (relax) or a single point calculation
    scalar_dict['variable_geometry'] = is_variable_geometry(xmldoc)

    # Sizes of orbital set (and non-zero interactions), and mesh
    no_u, nnz, mesh = get_sizes_info(xmldoc)
    if no_u is not None:
        scalar_dict['no_u'] = no_u
    if nnz is not None:
        scalar_dict['nnz'] = nnz
    if mesh is not None:
        scalar_dict['mesh'] = mesh

    return scalar_dict


def is_variable_geometry(xmldoc):
    """
    Try to guess whether the calculation involves changes in geometry.
    """
    itemlist = xmldoc.getElementsByTagName('module')
    for item in itemlist:
        # Check there is a step which is a "geometry optimization" one
        if 'dictRef' in list(item.attributes.keys()):
            ref = item.attributes['dictRef'].value
            # This is a very simple-minded approach, since
            # there might be Lua runs which are not properly
            # geometry optimizations.
            if ref in ("Geom. Optim", "LUA"):
                return True

    return False


def get_sizes_info(xmldoc):
    """
    Get the number of orbitals and non-zero interactions.
    """
    no_u = None
    nnz = None
    mesh = None

    itemlist = xmldoc.getElementsByTagName('module')
    for item in itemlist:
        # Process the first "step" module, which is a "geometry" one
        if 'serial' in list(item.attributes.keys()):
            # Get properties here
            props_list = item.getElementsByTagName('property')
            for prop in props_list:
                if 'dictRef' in list(prop.attributes.keys()):
                    if prop.attributes['dictRef'].value == "siesta:no_u":
                        scalar = prop.getElementsByTagName('scalar')[0]
                        no_u = int(scalar.childNodes[0].data)
                    if prop.attributes['dictRef'].value == "siesta:nnz":
                        scalar = prop.getElementsByTagName('scalar')[0]
                        nnz = int(scalar.childNodes[0].data)
                    if prop.attributes['dictRef'].value == "siesta:ntm":
                        array = prop.getElementsByTagName('array')[0]
                        mesh = [int(s) for s in array.childNodes[0].data.split()]

    return no_u, nnz, mesh


def get_last_structure(xmldoc, input_structure):
    """
    Get the final structure of a relaxation.
    """
    itemlist = xmldoc.getElementsByTagName('module')

    # Use the last "geometry" module, and not the "Finalization" one.
    finalmodule = None
    for item in itemlist:
        # Get a "geometry" module by the criteria:
        if 'serial' in list(item.attributes.keys()):
            if 'dictRef' in list(item.attributes.keys()):
                if item.attributes['dictRef'].value != "SCF":
                    finalmodule = item

    # In case there is no appropriate data, fall back and at least return the initial structure
    # (this should not be necessary, as the initial Geometry module is opened very soon)
    if finalmodule is None:
        return False, input_structure

    # When using floating sites, Siesta associates 'atomic positions' to them, and
    # the structure (and forces) in the XML file include these fake atoms.
    # In order to return physical structures and forces, we need to remove them.
    # Recall that the input structure is the physical one, as the floating sites
    # are specified in the 'basis' input

    number_of_real_atoms = len(input_structure.sites)

    atoms = finalmodule.getElementsByTagName('atom')
    cellvectors = finalmodule.getElementsByTagName('latticeVector')

    atomlist = []

    for atm in atoms[0:number_of_real_atoms]:
        kind = atm.attributes['elementType'].value
        x = atm.attributes['x3'].value
        y = atm.attributes['y3'].value
        z = atm.attributes['z3'].value
        atomlist.append([kind, [float(x), float(y), float(z)]])

    cell = []
    for latt in cellvectors:
        data = latt.childNodes[0].data.split()
        cell.append([float(s) for s in data])

    # Generally it is better to clone the input structure and reset the data, since site
    # 'names' are not handled by the CML file (at least not in Siesta versions <= 4.0)

    import copy

    from aiida.orm.nodes.data.structure import Site
    new_structure = input_structure.clone()
    new_structure.reset_cell(cell)
    new_structure.clear_sites()
    for indx in range(number_of_real_atoms):
        new_site = Site(site=input_structure.sites[indx])
        new_site.position = copy.deepcopy(atomlist[indx][1])
        new_structure.append_site(new_site)

    # The most obvious alternative does not work, as the reset method below does not
    # work if the numbers do not match.
    #
    ## new_pos = [atom[1] for atom in atomlist]
    ## new_structure.reset_sites_positions(new_pos)

    return True, new_structure


def get_last_structure_backup(retrieved_temporary_folder, input_structure, xv_name):
    """
    Extract final structure from XV file.

    Return ``(False, input_structure)`` if there is no retrieved temporary folder (for instance, when
    re-parsing a calculation run without ``retrieve_temporary_list``) or the XV file cannot be read.
    """
    from os.path import join

    import sisl

    if retrieved_temporary_folder is None:
        return False, input_structure

    xv_file = join(retrieved_temporary_folder, xv_name)
    try:
        geom = sisl.get_sile(xv_file).read_geometry()
    except Exception:
        # Missing or unreadable file: sisl raises different exceptions depending on the problem.
        return False, input_structure

    # Only keep atoms that are "real" atoms (not floating sites)
    number_of_real_atoms = len(input_structure.sites)
    idx_real = np.zeros(geom.na, dtype=bool)
    idx_real[0:number_of_real_atoms] = True
    geom_real = geom.sub(idx_real)

    # As in `get_last_structure`: clone the input structure and reset cell and positions, so that kind
    # names, masses and other site information of the input are kept (sisl returns Ang).
    from aiida.orm.nodes.data.structure import Site
    new_structure = input_structure.clone()
    new_structure.reset_cell(geom_real.cell.tolist())
    new_structure.clear_sites()
    for indx in range(number_of_real_atoms):
        new_site = Site(site=input_structure.sites[indx])
        new_site.position = geom_real.xyz[indx].tolist()
        new_structure.append_site(new_site)

    return True, new_structure


def get_final_forces_and_stress(xmldoc):
    """
    Extract final forces and stress as lists of lists.
    """
    itemlist = xmldoc.getElementsByTagName('module')

    # Note: In modern versions of Siesta, forces and stresses
    # are written in the "SCF Finalization" modules at the end
    # of each geometry step.
    # Search for the last one of those modules.

    scf_final = None
    for item in itemlist:
        if 'title' in list(item.attributes.keys()):
            # Get last scf finalization module
            if item.attributes['title'].value == "SCF Finalization":
                scf_final = item

    forces = None
    stress = None

    if scf_final is not None:
        props = scf_final.getElementsByTagName('property')
        for prop in props:
            if 'dictRef' in list(prop.attributes.keys()):

                if prop.attributes['dictRef'].value == 'siesta:forces':
                    mat = prop.getElementsByTagName('matrix')[0]
                    # Get flat list and reshape as list of lists
                    # using info on rows and columns in CML file
                    rows = int(mat.attributes['rows'].value)
                    cols = int(mat.attributes['columns'].value)
                    f = mat.childNodes[0].data.split()
                    f = [float(x) for x in f]
                    forces = [f[rows * i:rows * (i + 1)] for i in range(cols)]

                if prop.attributes['dictRef'].value == 'siesta:stress':
                    mat = prop.getElementsByTagName('matrix')[0]
                    # Get flat list and reshape as list of lists
                    # using info on rows and columns in CML file
                    rows = int(mat.attributes['rows'].value)
                    cols = int(mat.attributes['columns'].value)
                    s = mat.childNodes[0].data.split()
                    s = [float(x) for x in s]
                    stress = [s[rows * i:rows * (i + 1)] for i in range(cols)]

    return forces, stress


##################################
# END OF AUXILIARY FUNCTIONS SET #
##################################


class SiestaParser(Parser):
    """
    Parser for the output of Siesta.
    """

    _version = __version__

    def parse(self, **kwargs):
        """
        Receives in input a dictionary of retrieved nodes. Does all the logic here.
        """
        from aiida.engine import ExitCode

        parser_info = {}
        parser_info['parser_info'] = f'AiiDA Siesta Parser V. {self._version}'

        try:
            output_folder = self.retrieved
        except exceptions.NotExistent:
            raise OutputParsingError("Folder not retrieved")

        out_name = self.node.get_option('output_filename')
        if out_name not in output_folder.list_object_names():
            return self.exit_codes.OUT_PARSE_FAIL

        xml_name = str(self.node.get_option('prefix')) + ".xml"
        if xml_name not in output_folder.list_object_names():
            xmldoc = None
        else:
            try:
                xmldoc = get_parsed_xml_doc(output_folder, xml_name)
            except OutputParsingError:
                xmldoc = None

        if xmldoc is not None:
            result_dict = get_dict_from_xml_doc(xmldoc)
        else:
            self.logger.warning("Problem parsing XML file, attempting to extract info from backup files.")
            # Not passed when re-parsing calculations run without `retrieve_temporary_list`
            retrieved_temporary_folder = kwargs.get('retrieved_temporary_folder')
            result_dict = {}
            with output_folder.base.repository.open(out_name, mode='r') as handle:
                found = False
                for line in handle:
                    # Look for line of the form "Begin [ALGO] opt. move = N"
                    found = "Begin" in line and "opt. move" in line
                    if found:
                        break
                result_dict["variable_geometry"] = found

        output_dict = dict(list(result_dict.items()) + list(parser_info.items()))

        warnings_list = []

        json_name = self.node.process_class._JSON_FILE
        if json_name in output_folder.list_object_names():
            global_time, timing_decomp = get_timing_info(output_folder, json_name)
            if global_time is None:
                warnings_list.append(["Cannot fully parse the time.json file"])
            else:
                output_dict["global_time"] = global_time
                output_dict["timing_decomposition"] = timing_decomp

        basis_enthalpy_name = self.node.process_class._BASIS_ENTHALPY_FILE
        if basis_enthalpy_name in output_folder.list_object_names():
            with output_folder.base.repository.open(basis_enthalpy_name, mode='rb') as handle:
                bas_enthalpy = float(handle.read().split()[0])
            output_dict["basis_enthalpy"] = bas_enthalpy
            output_dict["basis_enthalpy_units"] = "eV"
        else:
            warnings_list.append(["BASIS_ENTHALPY file not retrieved"])

        harris_en_name = self.node.process_class._HARRIS_ENTHALPY_FILE
        if harris_en_name in output_folder.list_object_names():
            with output_folder.base.repository.open(harris_en_name, mode='rb') as handle:
                harr_enthalpy = float(handle.read().split()[0])
            output_dict["harris_basis_enthalpy"] = harr_enthalpy
            output_dict["harris_basis_enthalpy_units"] = "eV"
        else:
            warnings_list.append(["HARRIS_BASIS_ENTHALPY file not retrieved"])

        have_errors_to_analyse = False
        message_name = self.node.process_class._MESSAGES_FILE
        if message_name not in output_folder.list_object_names():
            # Perhaps using an old version of Siesta
            warnings_list.append(['WARNING: No MESSAGES file, could not check if calculation terminated correctly'])
        else:
            have_errors_to_analyse = True
            #succesful when "INFO: Job completed" is present in message files
            succesful, from_message = self._get_warnings_from_file(output_folder, message_name)
            warnings_list.append(from_message)
        output_dict["warnings"] = warnings_list

        # An output_parametrs port is always return, even if only parser's info are present
        output_data = Dict(output_dict)
        self.out('output_parameters', output_data)

        # When using floating sites, Siesta associates 'atomic positions' to them, and
        # the structure and forces in the XML file include these fake atoms.
        # In order to return physical structures and forces, we need to remove them.
        # Recall that the input structure is the physical one, and the floating sites
        # are specified in the 'basis' input
        physical_structure = self.node.inputs.structure
        number_of_real_atoms = len(physical_structure.sites)

        # If the structure has changed, save it
        if output_dict['variable_geometry']:
            in_struc = self.node.inputs.structure
            # The next function never fails. If problems arise, the initial structure is
            # returned. The input structure is also necessary because the CML file
            # traditionally contains only the atomic symbols and not the site names.
            # The returned structure does not have any floating atoms, they are removed
            # in the `get_last_structure` call.
            if xmldoc is not None:
                success, out_struc = get_last_structure(xmldoc, in_struc)
            else:
                xv_name = str(self.node.get_option('prefix')) + ".XV"
                success, out_struc = get_last_structure_backup(retrieved_temporary_folder, in_struc, xv_name)
            if not success:
                self.logger.warning("Problem in parsing final structure, returning inp structure in output_structure")

            self.out('output_structure', out_struc)

        # Attempt to parse forces and stresses. In case of failure "None" is returned.
        # Therefore the function never crashes
        if xmldoc is not None:
            forces, stress = get_final_forces_and_stress(xmldoc)
            if forces is not None and stress is not None:
                from aiida.orm import ArrayData
                arraydata = ArrayData()
                arraydata.set_array('forces', np.array(forces[0:number_of_real_atoms]))
                arraydata.set_array('stress', np.array(stress))
                self.out('forces_and_stress', arraydata)

        #Attempt to parse the ion files. Files ".ion.xml" are not produced by siesta if ions file are used
        #in input (`user-basis = T`). This explains the first "if" statement. The SiestaCal input is called
        #`ions__El` (El is the element label) therefore we look for the str "ions" in any of the inputs name.
        if not any(("ions" in inp for inp in self.node.inputs)):
            from aiida_siesta.data.ion import IonData
            ions = {}
            #Ions from the structure
            in_struc = self.node.inputs.structure
            for kind in in_struc.get_kind_names():
                ion_file_name = kind + ".ion.xml"
                if ion_file_name in output_folder.list_object_names():
                    with output_folder.base.repository.open(ion_file_name, mode='rb') as handle:
                        ions[kind] = IonData(handle)
                else:
                    self.logger.warning(f"no ion file retrieved for {kind}")
            #Ions from floating_sites
            if "basis" in self.node.inputs:
                basis_dict = self.node.inputs.basis.get_dict()
                if "floating_sites" in basis_dict:
                    floating_kinds = []
                    for orb in basis_dict["floating_sites"]:
                        if orb["name"] not in floating_kinds:
                            floating_kinds.append(orb["name"])
                            ion_file_name = orb["name"] + ".ion.xml"
                            if ion_file_name in output_folder.list_object_names():
                                with output_folder.base.repository.open(ion_file_name, mode='rb') as handle:
                                    ions[orb["name"]] = IonData(handle)
                            else:
                                self.logger.warning(f"no ion file retrieved for {orb['name']}")
            #Return the outputs
            if ions:
                self.out('ion_files', ions)

        # Error analysis
        if have_errors_to_analyse:
            # No metter if "INFO: Job completed" is present (succesfull) or not, we check for known
            # errors. They might apprear as WARNING (therefore with succesful True) or FATAL
            # (succesful False)
            # SIESTA stops with "FATAL: OUT_OF_TIME" when it reaches `maxwalltime`. A warning such as
            # GEOM_NOT_CONV may come before it in MESSAGES, so look for it first.
            if any('OUT_OF_TIME' in line for line in from_message):
                return self.exit_codes.OUT_OF_TIME
            for line in from_message:
                if 'split options' in line:
                    min_split = get_min_split(output_folder, out_name)
                    if min_split:
                        self.logger.error(f"Error in split_norm option. Minimum value is {min_split}")
                        return self.exit_codes.SPLIT_NORM
                if 'sys::die' in line:
                    #This is the situation when siesta dies with no specified error
                    #to be reported in "MESSAGES", unfortunately some interesting cases
                    #are treated in this way, we explore the .out file for more insights.
                    if is_polarization_problem(output_folder, out_name):
                        return self.exit_codes.BASIS_POLARIZ
                if 'SCF_NOT_CONV' in line:
                    return self.exit_codes.SCF_NOT_CONV
                if 'GEOM_NOT_CONV' in line:
                    return self.exit_codes.GEOM_NOT_CONV

        #Because no known error has been found, attempt to parse bands if requested
        namebandsfile = str(self.node.get_option('prefix')) + ".bands"
        if namebandsfile not in output_folder.list_object_names():
            if "bandskpoints" in self.node.inputs:
                return self.exit_codes.BANDS_FILE_NOT_PRODUCED
        else:
            #bands, coords = self._get_bands(bands_path)
            try:
                bands = self._get_bands(output_folder, namebandsfile)
            except (ValueError, IndexError):
                return self.exit_codes.BANDS_PARSE_FAIL
            from aiida.orm import BandsData
            arraybands = BandsData()
            #Reset the cell for KpointsData of bands, necessary
            #for bandskpoints without cell and if structure changed
            bkp = self.node.inputs.bandskpoints.clone()
            if output_dict['variable_geometry']:
                bkp.set_cell_from_structure(out_struc)
            else:
                bkp.set_cell_from_structure(self.node.inputs.structure)
            arraybands.set_kpointsdata(bkp)
            arraybands.set_bands(bands, units="eV")
            self.out('bands', arraybands)
            #bandsparameters = Dict(dict={"kp_coordinates": coords})
            #self.out('bands_parameters', bandsparameters)

        #Because no known error has been found, attempt to parse EPSIMG file if requested
        nameepsfile = str(self.node.get_option('prefix')) + ".EPSIMG"
        if nameepsfile not in output_folder.list_object_names():
            if "optical" in self.node.inputs:
                return self.exit_codes.EPS2_FILE_NOT_PRODUCED
        else:
            eps2_list = get_eps2(output_folder, nameepsfile)
            optical_eps2 = ArrayData()
            optical_eps2.set_array('e_eps2', np.array(eps2_list))
            self.out('optical_eps2', optical_eps2)

        #At the very end, return a particular exit code if "INFO: Job completed"
        #was not present in the MESSAGES file, but no known error is detected.
        if have_errors_to_analyse:
            if not succesful:
                self.logger.error(
                    'The calculation finished without "INFO: Job completed", but no '
                    'error could be processed. Might be that the calculation was killed externally'
                )
                # Pass on SIESTA's own error messages, if any. ABNORMAL_TERMINATION adds nothing.
                fatal = [
                    line.strip()
                    for line in from_message
                    if line.startswith('FATAL:') and 'ABNORMAL_TERMINATION' not in line
                ]
                if fatal:
                    return self.exit_codes.UNEXPECTED_TERMINATION.format(error='SIESTA error: ' + '; '.join(fatal))
                return self.exit_codes.UNEXPECTED_TERMINATION.format(error='unknown error')

        return ExitCode(0) if xmldoc is not None else self.exit_codes.XML_PARSE_FAIL

    def _get_warnings_from_file(self, output_folder, messages_name):
        """
        Generate a list of warnings from the 'MESSAGES' file.

        This file contains a line per message, prefixed with 'INFO', 'WARNING' or 'FATAL'.
        Returns a boolean indicating success (True) or failure (False) and a list of strings.
        """
        lines = output_folder.get_object_content(messages_name).split('\n')
        #print(handle)
        #lines = handle.read().split('\n')  # There will be a final '' element

        import re

        # Search for 'FATAL:' and 'WARNING:' messages, log them
        normal_end = False
        for line in lines:
            if re.match('^FATAL:.*$', line):
                self.logger.error(line)
            if re.match('^WARNING:.*$', line):
                self.logger.warning(line)
            if re.match('^INFO: Job completed.*$', line):
                normal_end = True

        #If there is "INFO: Job completed" we return True and possible warnings
        #in a list (lines)
        if normal_end:
            return True, lines[:-1]

        #Otherwise we return False and possible FATAL, WARNING in a list. If
        #no FATAL, WARNING are present, this means that MESSAGES file is eampty.
        #Therefore the list is eampty but the Bool knows that something was wrong.
        return False, lines[:-1]

    def _get_bands(self, output_folder, bands_name):
        """
        Parse the .bands file.

        The parsing is different depending on whether I have Bands or Points.
        I recognise these two situations by looking at bandskpoints.label
        (like I did in the plugin)
        """
        tottx = []
        with output_folder.base.repository.open(bands_name, mode='rb') as handle:
            tottx = handle.read().split()
        #ef = float(tottx[0])
        if self.node.inputs.bandskpoints.labels is None:
            #minfreq, maxfreq = float(tottx[1]), float(tottx[2])
            nbands, nspins, nkpoints = int(tottx[3]), int(tottx[4]), int(tottx[5])
            spinup = np.zeros((nkpoints, nbands))
            spindown = np.zeros((nkpoints, nbands))
            #coords = np.zeros(nkpoints)
            if nspins == 2:
                block_length = nbands * 2
            else:
                block_length = nbands
            for kp_indx in range(nkpoints):
                # coords[kp_indx] = float(tottx[kp_indx * (block_length + 3) + 6])
                for band_indx in range(nbands):
                    spinup[kp_indx, band_indx] = (float(tottx[kp_indx * (block_length + 3) + 6 + band_indx + 3]))
                    if nspins == 2:
                        # Need more test!!!
                        spindown[kp_indx,
                                 band_indx] = (float(tottx[kp_indx * (nbands * 2 + 3) + 6 + band_indx + 3 + nbands]))
        else:
            #mink, maxk = float(tottx[1]), float(tottx[2])
            #minfreq, maxfreq = float(tottx[3]), float(tottx[4])
            nbands, nspins, nkpoints = int(tottx[5]), int(tottx[6]), int(tottx[7])
            spinup = np.zeros((nkpoints, nbands))
            spindown = np.zeros((nkpoints, nbands))
            #coords = np.zeros(nkpoints)
            if nspins == 2:
                block_length = nbands * 2
            else:
                block_length = nbands

            for kp_indx in range(nkpoints):
                #coords[kp_indx] = float(tottx[kp_indx * (block_length + 1) + 8])
                for band_indx in range(nbands):
                    spinup[kp_indx, band_indx] = (float(tottx[kp_indx * (block_length + 1) + 8 + band_indx + 1]))
                    if nspins == 2:
                        spindown[kp_indx,
                                 band_indx] = (float(tottx[kp_indx * (nbands * 2 + 1) + 8 + band_indx + 1 + nbands]))
        if nspins == 2:
            bands = (spinup, spindown)
        elif nspins == 1:
            bands = spinup
        else:
            raise ValueError('detected nspin > 2, something wrong')

        return bands  #, coords
