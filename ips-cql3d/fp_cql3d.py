#! /usr/bin/env python
"""
CQL3D component, for RF diffusion from TORIC, GENRAY or AORSA.

Each step continues from the distribution functions of the step before. CQL3D starts its own clock at 0 in
each step, the driver adds up the time.

Global parameters in the config file:
  WAVE           IC (default), LH, EC, or HHFW (not implemented, stops). The RF diffusion comes from the
                 component in port RF_IC, RF_LH or RF_EC: toric, genray, or aorsa (not tested)
  SPECS          E, MIN, MIN+, MIN++ or CUSTOM, see common/evolved_species.f90. LH and EC: E
  CUSTOM_SPECS   names of species in the plasma state, for example  He3 T
  ENORM          keV, largest energy of the velocity mesh
  ENORM_E        keV, the same for electrons if ions evolve too
  NSURF_FP, RHO_FPLO, RHO_FPHI
                 number of flux surfaces, first and last one. If NSURF_FP is not given: lrz, rya of the template
  EQ_OVERRIDE    n (default): the equilibrium is CURRENT_EQDSK. y: the file eqdsk of INPUT_FILES
  CURRENT_STATE, CURRENT_EQDSK, CURRENT_CQL, CURRENT_DQL (rays of GENRAY)

Parameters in the section of the component:
  CQL3D_BIN, NPROC
  CQL3D_NML                           template of cqlinput
  NSTEPS_STR, DELTAT_STR              number of time steps for each call, and their length in s. DELTAT_STR = 0: ramp,
                                      see RAMP. If they are not given: nstop, dtr, .. of the template
  CQLINPUT_UPDATER                    see utilities/cqlinput.py
  NPPN, CORES_PER_NODE, LAUNCH_ARGS   see utilities/launch_options.py
  CQL3D_TIME_LIMIT                    s, default: no limit
"""
import glob
import os
import shutil

from ipsframework import Component
from netCDF4 import Dataset

import rf_ports
import run_files
from cqlinput import convert_cqlinput, cql3d_output_file
from fortran_programs import run_program, write_namelist
from get_IPS_config_parameters import get_param
from launch_options import run_task
from new_files import remove_old, require_new

# Time step in s for DELTAT_STR = 0: in iterations before the first number, the second one, then LAST_STEP
RAMP = ((5, 1.e-5), (10, 1.e-4), (30, 1.e-3), (40, 5.e-3))
LAST_STEP = 1.e-2


class cql3d(Component):

    def __init__(self, services, config):
        Component.__init__(self, services, config)
        self.steps = 0
        self.start = None
        print('Created %s' % self.__class__)

    def init(self, timeStamp=0):
        print('\ncql3d.init() called')
        run_files.check_state_files(self, ['du0u0_input*', get_param(self, 'CURRENT_CQL', 'cql3d.nc')])
        for name in ('NPROC', 'BIN_PATH', 'CQL3D_BIN', 'CQL3D_NML', 'INPUT_FILES', 'OUTPUT_FILES', 'RESTART_FILES'):
            get_param(self, name)
        rf_ports.rf_code(self, get_param(self, 'WAVE', 'IC').upper())       # stops if there is none

    def restart(self, timeStamp=0):
        print('\ncql3d.restart() called')
        services = self.services
        self.init(timeStamp)
        services.get_restart_files(services.get_config_param('RESTART_ROOT'), services.get_config_param('RESTART_TIME'),
                                   self.RESTART_FILES)
        run_files.restore(self, [get_param(self, 'CURRENT_CQL', 'cql3d.nc')])

    def time_step(self, iteration):
        """Time step in s, None: as in the template"""
        step = get_param(self, 'DELTAT_STR', None, float)
        if step == 0.:
            step = next((dt for n, dt in RAMP if iteration < n), LAST_STEP)
        return step

    def step(self, timeStamp, iteration=None, pscale=None, retry=False, with_rf=True, **kwargs):
        """One CQL3D run.
          iteration   from 1, only for the ramp of the time step. Default: number of the call
          pscale      factors for the diffusion coefficients of each species
          retry       repeat the step before, with other factors
          with_rf     False: no RF diffusion, to get first distribution functions. The results are not stored
        Returns the length of the run in s, and the RF power in W for each evolved species."""
        print('\ncql3d.step() called')
        services = self.services
        services.stage_state()
        services.stage_input_files(self.INPUT_FILES)
        if not retry:
            self.steps += 1
        shutil.copyfile(self.CQL3D_NML, 'cqlinput')
        if not get_param(self, 'EQ_OVERRIDE', False, bool):
            shutil.copyfile(get_param(self, 'CURRENT_EQDSK'), 'eqdsk')

        state = get_param(self, 'CURRENT_STATE')
        cql_file = get_param(self, 'CURRENT_CQL', 'cql3d.nc')
        wave = get_param(self, 'WAVE', 'IC').upper()
        rf_code = rf_ports.rf_code(self, wave) if with_rf else 'NONE'
        species = {'specs': get_param(self, 'SPECS', 'MIN' if wave == 'IC' else 'E'),
                   'custom_specs': get_param(self, 'CUSTOM_SPECS', None)}

        # Distribution functions at the start of the step. A retry does not use those of the last try
        if not retry:
            start = os.path.realpath(run_files.state_file(self, cql_file))
            self.start = start if os.path.isfile(start) and os.path.getsize(start) > 0 else None
        remove_old(['distrfunc.nc'])
        if self.start:
            run_files.link(self.start, 'distrfunc.nc')
        print('start: ', self.start or 'Maxwellian')

        # Source of the RF diffusion
        if rf_code == 'GENRAY':
            rays = get_param(self, 'CURRENT_DQL', 'genray.nc')
            if rays != 'genray.nc':
                shutil.copyfile(rays, 'genray.nc')

        # Input files
        write_namelist('cql3d_prepare.nml', 'cql3d_prepare_nml', {
            'cur_state_file': state,
            'wave': wave,
            'rf_code': rf_code,
            **species,
            'restart': 'enabled' if self.start else 'disabled',
            'nsteps': get_param(self, 'NSTEPS_STR', None, int),
            'arg_deltat': self.time_step(iteration or self.steps),
            'arg_enorm': get_param(self, 'ENORM', None, float),
            'arg_enorm_e': get_param(self, 'ENORM_E', None, float),
            'arg_nsurf_fp': get_param(self, 'NSURF_FP', None, int),
            'arg_rho_fplo': get_param(self, 'RHO_FPLO', None, float),
            'arg_rho_fphi': get_param(self, 'RHO_FPHI', None, float),
            'pscale': pscale})
        run_program(self, 'prepare_cql3d_input', 'log_prepare_cql3d_input')
        shutil.copyfile('cqlinput_new', 'cqlinput')
        convert_cqlinput(self)
        coefficients = []
        if rf_code in ('TORIC', 'AORSA'):
            with open('evolved_species.dat') as f:       # name, index in TORIC, harmonic, coefficient file
                coefficients = [line.split()[3] for line in f]
            for name in coefficients:
                run_files.link_state(self, name)

        # CQL3D
        output = cql3d_output_file('cqlinput')
        archive = ['%s_rdc.%d.nc' % (os.path.splitext(output)[0], k + 1) for k in range(len(coefficients))]
        rays_out = os.path.splitext(output)[0] + '_krf*.nc'       # GENRAY: the rays with the power in CQL3D
        remove_old([output] + archive + glob.glob(rays_out))
        run_task(self, self.NPROC, self.CQL3D_BIN, 'log.cql3d', timeout=get_param(self, 'CQL3D_TIME_LIMIT', -1, float))
        require_new([output] + archive, 'CQL3D')
        with Dataset(output) as nc:
            time = float(nc['time'][-1])
            power = [float(p) for p in nc['powers_int'][-1, :, 4]]       # RF
        print('time (s), RF power (W): ', time, power)

        if not with_rf:
            run_files.move(output, 'cql3d_initial.nc')
            run_files.link('cql3d_initial.nc', run_files.state_file(self, cql_file))
            return time, power

        # Powers and currents to the plasma state. It was staged at the start of this step, so this must not run
        # at the same time as another component that changes the state
        write_namelist('cql3d_process.nml', 'cql3d_process_nml',
                       {'cur_state_file': state, 'cql3d_output_file': output, 'wave': wave, **species})
        run_program(self, 'process_cql3d_output', 'log_process_cql3d_output')
        services.update_state([state])

        # Results
        run_files.save_outputs(self, timeStamp, [output] + archive + sorted(glob.glob(rays_out)),
                               skip=['cqlinput_new', 'cql3d_initial.nc', 'du0u0_input*', 'grfont.dat', 'genray.nc'])
        if output != 'cql3d.nc':        # the same name in all runs
            run_files.link(output, os.path.join(run_files.results_dir(self, timeStamp), 'cql3d.nc'))
        run_files.link(output, run_files.state_file(self, cql_file))
        return time, power

    def checkpoint(self, timestamp=0.0):
        print('cql3d.checkpoint() called')
        self.services.save_restart_files(timestamp, self.RESTART_FILES)
        run_files.checkpoint(self, timestamp, links=[get_param(self, 'CURRENT_CQL', 'cql3d.nc')])

    def finalize(self, timestamp=0.0):
        print('cql3d.finalize() called')
