#! /usr/bin/env python
"""
AORSA component, for ion cyclotron waves (port RF_IC). SF 10/2023

Not tested since the change to driver_rf_cql3d.py and to large files which are stored only once (12/2026).

AORSA always needs distribution functions of CQL3D: at the start the driver gets them from a CQL3D run
without RF.

Global parameters in the config file: SPECS (MIN or MIN+), CURRENT_STATE, CURRENT_EQDSK, CURRENT_CQL

Parameters in the section of the component:
  AORSA_BIN, NPROC
  NPPN, CORES_PER_NODE, LAUNCH_ARGS   see utilities/launch_options.py
  AORSA_TIME_LIMIT                    s, default 1600
"""
import os

from ipsframework import Component

import run_files
from fortran_programs import run_program, write_namelist
from get_IPS_config_parameters import get_param
from launch_options import run_task
from new_files import remove_old, require_new

COEFFICIENTS = 'du0u0_input*'

# Coefficients in the output of AORSA, in the order of the species in CQL3D: minority, thermal ion
OUTPUT = {'MIN': ['out_cql3d.coef2'], 'MIN+': ['out_cql3d.coef2', 'out_cql3d.coef1']}


class aorsa(Component):

    def __init__(self, services, config):
        Component.__init__(self, services, config)
        print('Created %s' % self.__class__)

    def init(self, timeStamp=0):
        print('\naorsa.init() called')
        run_files.check_state_files(self, [COEFFICIENTS, get_param(self, 'CURRENT_CQL', 'cql3d.nc')])
        for name in ('NPROC', 'BIN_PATH', 'AORSA_BIN', 'INPUT_FILES', 'OUTPUT_FILES', 'RESTART_FILES'):
            get_param(self, name)
        if get_param(self, 'WAVE', 'IC').upper() != 'IC':
            raise Exception('The AORSA component is only for WAVE = IC')
        if get_param(self, 'SPECS').upper() not in OUTPUT:
            raise Exception('The AORSA component is only for SPECS = %s' % ' or '.join(OUTPUT))

    def restart(self, timeStamp=0):
        print('\naorsa.restart() called')
        services = self.services
        self.init(timeStamp)
        services.get_restart_files(services.get_config_param('RESTART_ROOT'), services.get_config_param('RESTART_TIME'),
                                   self.RESTART_FILES)
        run_files.restore(self, [COEFFICIENTS])

    def step(self, timeStamp, **kwargs):
        print('\naorsa.step() called')
        services = self.services
        services.stage_state()
        services.stage_input_files(self.INPUT_FILES)
        cql_file = get_param(self, 'CURRENT_CQL', 'cql3d.nc')
        specs = get_param(self, 'SPECS').upper()

        write_namelist('aorsa_prepare.nml', 'aorsa_prepare_nml', {
            'cur_state_file': get_param(self, 'CURRENT_STATE'),
            'cur_geq_file': get_param(self, 'CURRENT_EQDSK'),
            'cur_cql_file': cql_file,
            'arg_specs': specs,
            'arg_src_indx': 1,
            'arg_nphi_indx': 0})
        run_program(self, 'prepare_aorsa_input', 'log_prepare_aorsa_input')

        run_files.link_state(self, cql_file)
        remove_old(OUTPUT[specs])
        run_task(self, self.NPROC, self.AORSA_BIN, os.path.join(services.get_working_dir(), 'log.aorsa'),
                 timeout=get_param(self, 'AORSA_TIME_LIMIT', 1600., float))
        require_new(OUTPUT[specs], 'AORSA')

        # Only the last coefficients are kept, in the state folder. CQL3D stores its own copy as netCDF
        services.update_state()
        for i, name in enumerate(OUTPUT[specs]):
            run_files.move(name, run_files.state_file(self, 'du0u0_input_%d' % (i + 1)))
        run_files.save_outputs(self, timeStamp, [], skip=[COEFFICIENTS, 'grfont.dat'])

    def checkpoint(self, timestamp=0.0):
        print('aorsa.checkpoint() called')
        self.services.save_restart_files(timestamp, self.RESTART_FILES)
        run_files.checkpoint(self, timestamp, copies=run_files.in_state(self, COEFFICIENTS))

    def finalize(self, timestamp=0.0):
        print('aorsa.finalize() called')
