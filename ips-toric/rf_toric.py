#! /usr/bin/env python
"""
TORIC component, for ion cyclotron waves (port RF_IC) and lower hybrid waves (port RF_LH).

One run of TORIC Turbo gives the wave fields (toric_sol.cdf, TORIC.cdf) and the quasilinear diffusion
coefficients for CQL3D, one file du0u0_input_k for each species that CQL3D evolves. TORIC reads the
distribution functions of CQL3D from its netCDF file.

Global parameters in the config file:
  WAVE           IC (default), LH, or HHFW (not implemented, stops)
  SPECS          E, MIN, MIN+, MIN++ or CUSTOM, see common/evolved_species.f90. LH: E
  CUSTOM_SPECS   names of species in the plasma state, for example  He3 T
  ENORM          keV, energy at the edge of the velocity mesh of CQL3D
  NSURF_FP, RHO_FPLO, RHO_FPHI
                 flux surfaces of CQL3D. If NSURF_FP is not given: NPSI_QLD, RHO_MIN, RHO_MAX of machine.inp
  CURRENT_STATE, CURRENT_EQDSK, CURRENT_CQL

Parameters in the section of the component:
  TORIC_BIN, GEQXPL_BIN, NPROC
  NPPN, CORES_PER_NODE, LAUNCH_ARGS   see utilities/launch_options.py
  TORIC_TIME_LIMIT                    s, default: no limit
  NUM_TORIC_TRIES                     default 1
  FORCE_DEFAULTS                      1: safe settings instead of those in machine.inp, 2: also the resolution
  DO_PY_PLOTS                         1: plots with toric_tools.py
  INPUT_SUFFIX                        use machine.inp_<suffix>
"""
import os
import shutil

from ipsframework import Component
from netCDF4 import Dataset

import run_files
from fortran_programs import run_program, write_namelist
from get_IPS_config_parameters import get_param
from launch_options import run_task
from new_files import remove_old, require_new

COEFFICIENTS = 'du0u0_input*'


class toric(Component):

    def __init__(self, services, config):
        Component.__init__(self, services, config)
        print('Created %s' % self.__class__)

    def init(self, timeStamp=0):
        print('\ntoric.init() called')
        run_files.check_state_files(self, [COEFFICIENTS, get_param(self, 'CURRENT_CQL', 'cql3d.nc')])
        for name in ('NPROC', 'BIN_PATH', 'TORIC_BIN', 'GEQXPL_BIN', 'INPUT_FILES', 'OUTPUT_FILES', 'RESTART_FILES'):
            get_param(self, name)

    def restart(self, timeStamp=0):
        print('\ntoric.restart() called')
        services = self.services
        self.init(timeStamp)
        services.get_restart_files(services.get_config_param('RESTART_ROOT'), services.get_config_param('RESTART_TIME'),
                                   self.RESTART_FILES)
        run_files.restore(self, [COEFFICIENTS])

    def step(self, timeStamp, maxwellian=False, **kwargs):
        """One TORIC run. With maxwellian=True all species are Maxwellian, otherwise the evolved species have the
        distribution functions of CQL3D. Returns the absorbed power in W for the evolved ions, in the order of the
        coefficient files, None for electrons."""
        print('\ntoric.step() called')
        services = self.services
        services.stage_state()
        services.stage_input_files(self.INPUT_FILES)
        suffix = get_param(self, 'INPUT_SUFFIX', '')
        if suffix:
            shutil.copyfile('machine.inp_' + suffix, 'machine.inp')

        state = get_param(self, 'CURRENT_STATE')
        wave = get_param(self, 'WAVE', 'IC').upper()
        cql_file = get_param(self, 'CURRENT_CQL', 'cql3d.nc')

        # Input files
        write_namelist('toric_prepare.nml', 'toric_prepare_nml', {
            'cur_state_file': state,
            'cur_cql_file': cql_file,
            'arg_wave': wave,
            'arg_specs': get_param(self, 'SPECS', 'E' if wave == 'LH' else 'MIN'),
            'arg_custom_specs': get_param(self, 'CUSTOM_SPECS', None),
            'arg_inumin_mode': 'Maxwell' if maxwellian else 'nonMaxwell',
            'arg_enorm': get_param(self, 'ENORM', None, float),
            'arg_nsurf_fp': get_param(self, 'NSURF_FP', None, int),
            'arg_rho_fplo': get_param(self, 'RHO_FPLO', None, float),
            'arg_rho_fphi': get_param(self, 'RHO_FPHI', None, float),
            'force_defaults': get_param(self, 'FORCE_DEFAULTS', None, int)})
        run_program(self, 'prepare_toric_input', 'log_prepare_toric_input')
        run_program(self, [self.GEQXPL_BIN, '@equigs_gen', '/g_filename=' + get_param(self, 'CURRENT_EQDSK'),
                           '/equigs_filename=equigs.data'], 'log_geqxpl')
        with open('evolved_species.dat') as f:       # name, index in TORIC, harmonic, coefficient file
            evolved = [line.split() for line in f]
        coefficients = [line[3] for line in evolved]

        # TORIC
        if not maxwellian:
            run_files.link_state(self, cql_file)
        remove_old(['toric_sol.cdf', 'TORIC.cdf'] + coefficients)
        print('%s distribution functions, %s processes' % ('Maxwellian' if maxwellian else 'numerical', self.NPROC))
        run_task(self, self.NPROC, self.TORIC_BIN, os.path.join(services.get_working_dir(), 'log.toric'),
                 timeout=get_param(self, 'TORIC_TIME_LIMIT', -1, float), tries=get_param(self, 'NUM_TORIC_TRIES', 1, int))
        require_new(['toric_sol.cdf', 'TORIC.cdf'] + coefficients, 'TORIC')

        # Powers to the plasma state. For LH they come from CQL3D
        if wave == 'IC':
            write_namelist('toric_process.nml', 'toric_process_nml',
                           {'cur_state_file': state, 'toric_output_file': 'toric_sol.cdf'})
            run_program(self, 'process_toric_output', 'log_process_toric_output')
        if get_param(self, 'DO_PY_PLOTS', False, bool):
            self.plots(state, wave)
        power = self.absorbed_power(state, evolved) if wave == 'IC' else [None]*len(evolved)

        # Only the last coefficients are kept, in the state folder. CQL3D stores its own copy as netCDF
        services.update_state([state])
        remove_old([run_files.state_file(self, old) for old in run_files.in_state(self, COEFFICIENTS)])
        for name in coefficients:
            run_files.move(name, run_files.state_file(self, name))
        run_files.save_outputs(self, timeStamp, ['toric_sol.cdf', 'TORIC.cdf'], skip=[COEFFICIENTS])
        return power

    def plots(self, state, wave):
        import toric_tools
        run = toric_tools.toric_analysis('TORIC.cdf')
        if wave == 'IC':
            run.mode = 'ICRF'
            with Dataset(state) as ps:       # index of the minority in the ion species of TORIC, from 0
                minority = int(ps['rfmin_to_alla'][0]) - 1 if 'rfmin_to_alla' in ps.variables else -1
            run.threeplots(min_indx=minority)
        else:
            run.threeplots()

    def absorbed_power(self, state, evolved):
        with Dataset(state) as ps:
            total = float(ps['power_ic'][0])
        with Dataset('toric_sol.cdf') as nc:
            total = total/float(nc['total_power'][...].ravel()[0])
            harmonics = {'1': nc['ICfund_power_ions'][...].ravel(), '2': nc['ICharm_pwer_ions'][...].ravel()}
            power = [float(harmonics[h][int(k) - 1])*total if h in harmonics else None for _, k, h, _ in evolved]
        print('absorbed power (W): ', dict(zip([line[0] for line in evolved], power)))
        return power

    def checkpoint(self, timestamp=0.0):
        print('toric.checkpoint() called')
        self.services.save_restart_files(timestamp, self.RESTART_FILES)
        run_files.checkpoint(self, timestamp, copies=run_files.in_state(self, COEFFICIENTS))

    def finalize(self, timestamp=0.0):
        print('toric.finalize() called')
