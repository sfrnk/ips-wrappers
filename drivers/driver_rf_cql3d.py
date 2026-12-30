#! /usr/bin/env python
"""
Driver for the iteration of an RF code with CQL3D, for all waves and RF codes.

  start            RF code with Maxwellian distribution functions, at t_0 = 0
  iteration n      EPA model, CQL3D from t_n-1 to t_n with the RF diffusion of t_n-1,
                   RF code with the distribution functions of t_n, checkpoint of t_n

The time is that of CQL3D. Results are in simulation_results/<t>, with t in ms at the start of a step: in
the folder of t_n are the results of the RF code with the distribution functions of t_n, and of the CQL3D
step which starts there and uses the diffusion coefficients of this RF run.

Global parameters in the config file:
  WAVE       IC (default): RF code in port RF_IC. LH: port RF_LH. EC: port RF_EC
  RF_CODE    TORIC (default), GENRAY, or AORSA (not tested)
  PWRSCALE   TRUE: in each step CQL3D is repeated with other factors for the diffusion coefficients, until each
             ion species absorbs the same power as in the RF code (5%, at most MAX_TRIES times). Only for IC
  [TIME_LOOP]   only NSTEP counts, the number of iterations in this run. After a restart these are further
             iterations. The length of a step is in the section of CQL3D

Parameter in the section of the driver:
  INIT_ONLY  TRUE: stop after the initialization
"""
import json
import os

from ipsframework import Component
from netCDF4 import Dataset

import run_files
from get_IPS_config_parameters import get_param

MAX_TRIES = 10
CLOCK = 'driver_clock.json'


def time_tag(seconds):
    """Name of a time in the results: ms, resolution 1 microsecond"""
    return '%.3f' % (1.e3*seconds)


class rf_cql3d_driver(Component):

    def __init__(self, services, config):
        Component.__init__(self, services, config)
        print('Created %s' % self.__class__)

    def init(self, timestamp=0):
        return

    def step(self, timestamp=0):
        services = self.services
        services.stage_state()
        services.stage_input_files(self.INPUT_FILES)

        wave = get_param(self, 'WAVE', 'IC').upper()
        self.rf_code = get_param(self, 'RF_CODE', 'TORIC').upper()
        rf_port = {'IC': 'RF_IC', 'LH': 'RF_LH', 'EC': 'RF_EC'}.get(wave)
        if rf_port is None:
            raise Exception('WAVE = %s is not implemented. Choices: IC, LH, EC' % wave)
        if self.rf_code not in ('TORIC', 'GENRAY', 'AORSA'):
            raise Exception('RF_CODE = %s is unknown. Choices: TORIC, GENRAY, AORSA' % self.rf_code)
        scale_power = get_param(self, 'PWRSCALE', False, bool)
        if scale_power and (wave != 'IC' or self.rf_code != 'TORIC'):
            raise Exception('PWRSCALE is only for WAVE = IC and RF_CODE = TORIC')

        # Components. INIT and DRIVER are already there
        names = [n for n in services.get_config_param('PORTS')['NAMES'].split() if n != 'DRIVER']
        for name in (rf_port, 'FP'):
            if name not in names:
                raise Exception('Port %s is missing in the config file' % name)
        self.ports = {name: services.get_port(name) for name in names}
        physics = [name for name in names if name != 'INIT']

        # Start or restart
        first = 1
        time, power, pscale = 0., None, None
        restart = services.get_config_param('SIMULATION_MODE') == 'RESTART'
        if restart:
            clock = self.read_clock()
            first, time, power, pscale = clock['iteration'] + 1, clock['time'], clock['power'], clock['pscale']
            print('Restart after iteration %d, at %s ms' % (first - 1, time_tag(time)))
        last = first + len(services.get_time_loop()) - 2
        t = time_tag(time)
        for name in physics:
            self.call(name, 'restart' if restart else 'init', t)
        self.set_state_time(time, time, start=not restart)
        if get_param(self, 'INIT_ONLY', False, bool):
            print('INIT_ONLY: intentional stop after the initialization')
            return

        if not restart:
            services.update_time_stamp(t)
            print('\nDriver: start at %s ms' % t)
            if self.rf_code == 'AORSA':       # always needs distribution functions of CQL3D
                self.call('FP', 'step', t, iteration=1, with_rf=False)
            power = self.rf_step(rf_port, t, maxwellian=True)
            services.stage_state()
            services.stage_output_files(t, self.OUTPUT_FILES)

        others = [name for name in physics if name not in (rf_port, 'FP', 'EPA', 'MONITOR')]
        if others:
            services.warning('Components of the ports %s are initialized, but have no step in this driver', others)

        for n in range(first, last + 1):
            print('\nDriver: iteration %d, CQL3D from %s ms' % (n, t))
            services.update_time_stamp(t)
            self.set_state_time(time, time)
            if 'EPA' in physics:
                self.call('EPA', 'step', t)
            length, pscale = self.fp_step(t, n, power if scale_power else None, pscale)

            start, time = time, time + length
            if time_tag(time) == t:
                raise Exception('The CQL3D step of %g s is shorter than the resolution of the time in the results, '
                                '1 microsecond' % length)
            t = time_tag(time)
            print('\nDriver: iteration %d, RF at %s ms' % (n, t))
            services.update_time_stamp(t)
            self.set_state_time(start, time)
            power = self.rf_step(rf_port, t)
            if 'MONITOR' in physics:
                self.call('MONITOR', 'step', t)

            services.stage_state()
            services.stage_output_files(t, self.OUTPUT_FILES)
            # Force: always at the end. Only one call for each time, or the framework deletes this checkpoint too
            if services.checkpoint_components(list(self.ports.values()), t, Force=n == last) is not None:
                self.write_clock(t, {'iteration': n, 'time': time, 'power': power, 'pscale': pscale})

        for name in physics:
            self.call(name, 'finalize', t)

    def call(self, port, method, *args, **kwargs):
        print('%s %s' % (port, method))
        try:
            return self.services.call(self.ports[port], method, *args, **kwargs)[0]     # a tuple of one value
        except Exception:
            self.services.exception('%s %s failed', port, method)
            raise

    def rf_step(self, port, t, maxwellian=False):
        """Returns the absorbed power for each evolved species, if the code gives it"""
        kwargs = {'maxwellian': maxwellian} if self.rf_code == 'TORIC' else {}
        return self.call(port, 'step', t, **kwargs)

    def fp_step(self, t, iteration, target, pscale):
        """CQL3D step. With the target powers of each species in W: repeated with other factors pscale for the
        coefficients. Returns the length of the step in s, and the factors"""
        length, power = self.call('FP', 'step', t, iteration=iteration, pscale=pscale)
        if target is None:
            return length, pscale
        pscale = pscale or [1.]*len(power)
        for i in range(1, MAX_TRIES + 1):
            # not for electrons (None) and species without power
            ratio = [a/b if a and a > 0. and b > 0. else 1. for a, b in zip(target, power)]
            print('power scaling, try %d: factors %s, power in the RF code/CQL3D %s' % (i, pscale, ratio))
            if all(abs(r - 1.) <= 0.05 for r in ratio):
                break
            if i == MAX_TRIES:
                self.services.warning('The power of CQL3D does not agree with the RF code after %d tries', i)
                break
            pscale = [p*r for p, r in zip(pscale, ratio)]
            length, power = self.call('FP', 'step', t, iteration=iteration, pscale=pscale, retry=True)
        return length, pscale

    def set_state_time(self, t0, t1, start=False):
        """Time of the plasma state in s"""
        state = self.services.get_config_param('CURRENT_STATE')
        self.services.stage_state()
        with Dataset(state, 'r+') as ps:
            for name, value in (('t0', t0), ('t1', t1), ('tfinal', t1)) + ((('tinit', t0),) if start else ()):
                ps[name][...] = value
        self.services.update_state([state])

    # The framework calls checkpoint only for the other components
    def write_clock(self, t, values):
        folder = run_files.restart_dir(self, t)
        os.makedirs(folder, exist_ok=True)
        with open(os.path.join(folder, CLOCK), 'w') as f:
            json.dump(values, f)

    def read_clock(self):
        get = self.services.get_config_param
        name = os.path.join(run_files.restart_dir(self, get('RESTART_TIME'), get('RESTART_ROOT')), CLOCK)
        if not os.path.isfile(name):
            raise Exception('No %s: this checkpoint is not from driver_rf_cql3d.py' % name)
        with open(name) as f:
            return json.load(f)

    def checkpoint(self, timestamp=0.0):
        return

    def finalize(self, timestamp=0.0):
        return
