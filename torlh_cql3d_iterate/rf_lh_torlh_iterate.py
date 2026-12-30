#! /usr/bin/env python

"""
Lower hybrid waves with TORIC Turbo (WAVE = 'LH'), which has replaced TORLH. Adapted from
rf_lh_torlh.py (7-24-2015).

One run gives the solution (toric_sol.cdf, TORIC.cdf) and the quasilinear diffusion coefficients of
the electrons for CQL3D (du0u0_input). It reads the electron distribution function of CQL3D itself.
The runs of TORLH with toricmode = 'qldce', and the code ImChizz, are not needed.

Keyword arguments of STEP, which become command line arguments of prepare_torlh_input_abr:
  inumin_Mode = 'Maxwell' (default) or 'nonMaxwell', which needs the file CURRENT_CQL
  isol_Mode   = '1' (default) or '0'
  toric_Mode  = 'toric', the only value

ENORM is a global config parameter, because CQL3D needs the same value.

Optional parameters in the config section: NPPN, CORES_PER_NODE, LAUNCH_ARGS (see
utilities/launch_options.py), TORLH_TIME_LIMIT (s), NUM_TORLH_TRIES, INPUT_SUFFIX.

There is no process_output code yet, so the power profiles of TORIC do not go to the plasma state.
Those of CQL3D do.

N.B. This component uses services.update_state() which overwrites all state files. To use this in a
concurrent simulation should use merge_current_state instead.
"""
import sys
import os
import subprocess
import getopt
import shutil
import string
from netCDF4 import *
from ipsframework import Component
from launch_options import run_task
from new_files import remove_old, require_new

class torlh (Component):

    def __init__(self, services, config):
        Component.__init__(self, services, config)
        print('Created %s' % (self.__class__))

# ------------------------------------------------------------------------------
#
# init function
#
# ------------------------------------------------------------------------------


    def init(self, timeStamp=0):
        print('\ntorlh.init() called')

        services = self.services
        workdir = services.get_working_dir()

    # Get global configuration parameters
        cur_state_file = self.try_get_config_param(services,'CURRENT_STATE')
        cur_eqdsk_file = self.try_get_config_param(services,'CURRENT_EQDSK')
        cur_cql_file = self.try_get_config_param(services,'CURRENT_CQL')

    # Get component-specific configuration parameters. Note: Not all of these are
    # used in 'init' but if any are missing we get an exception now instead of
    # later
        BIN_PATH = self.try_get_component_param(services,'BIN_PATH')
        RESTART_FILES = self.try_get_component_param(services,'RESTART_FILES')
        NPROC = self.try_get_component_param(services,'NPROC')

        self.TORLH_TIME_LIMIT = self.try_get_component_param(services,'TORLH_TIME_LIMIT', \
                                optional = True)
        if self.TORLH_TIME_LIMIT == None: 
            self.TORLH_TIME_LIMIT = -1
            
        self.NUM_TORLH_TRIES = self.try_get_component_param(services,'NUM_TORLH_TRIES', \
                                optional = True)
        if self.NUM_TORLH_TRIES == None: 
            self.NUM_TORLH_TRIES = 1
        
        torlh_log = os.path.join(workdir, 'log.torlh')

      # Copy plasma state files over to working directory
        try:
            services.stage_state()
        except Exception:
            logMsg = 'Error in call to stage_state()'
            self.services.exception(logMsg)
            raise 

      # Get input files
        try:
            services.stage_input_files(self.INPUT_FILES)
        except:
            logMsg = 'Error in call to stageInputFiles()'
            self.services.exception(logMsg)
            raise

      # Copy machine.inp_<suffix> to generic file name -> machine.inp if there is
      # a suffix
        try:
            suffix = self.INPUT_SUFFIX
            have_suffix = True
        # If suffix is not empty put an underscore in front of it.
            if len(suffix) > 0:
                print('INPUT_SUFFIX = ', suffix)
                suffix = '_' + suffix
        # If suffix is empty you don't really have one
            else:
                have_suffix = False
        except:
            have_suffix = False
            pass

        # If there is a non-empty suffix, copy to generic filename
        if have_suffix:
            try:
                shutil.copyfile('machine.inp' + suffix, 'machine.inp')
            except IOError as xxx_todo_changeme:
                (errno, strerror) = xxx_todo_changeme.args
                print('Error copying file %s to %s' % ('machine.inp' + suffix, 'machine.inp', strerror))
                logMsg = 'Error copying machine.inp_<suffix> -> machine.inp'
                services.exception(logMsg)
                raise

        do_init = os.path.join(self.BIN_PATH, 'do_torlh_init_abr')
        retcode = subprocess.call([do_init, cur_state_file])
        if (retcode != 0):
            logMsg = 'Error in call to torlh_init'
            self.services.error(logMsg)
            raise Exception(logMsg)
            
      # Update plasma state files in plasma_state work directory
        try:
            services.update_state()
        except Exception:
            logMsg = 'Error in call to update_state()'
            self.services.exception(logMsg)
            raise 

      # Archive output files
      # N.B.  do_torlh_init does not produce a complete set of torlh output
      #       files.  This causes an error in stage_output_files().  To
      #       solve this we generate a dummy set of output files here with
      #       system call 'touch'
        for file in self.OUTPUT_FILES.split():
            print('touching ', file)
            subprocess.call(['touch', file])
      # Now stage them
        try:
            services.stage_output_files(timeStamp, self.OUTPUT_FILES)
        except Exception:
            logMsg = 'Error in call to stage_output_files()'
            self.services.exception(logMsg)
            raise 

        return 0

# ------------------------------------------------------------------------------
#
# RESTART function
# Gets restart files from restart directory
# Loads the global configuration parameters from the config file
#
# ------------------------------------------------------------------------------

    def restart(self, timeStamp):
        print('\ntorlh.restart() called')

        services = self.services
        workdir = services.get_working_dir()

      # Get restart files listed in config file.
        try:
            restart_root = services.get_config_param('RESTART_ROOT')
            restart_time = services.get_config_param('RESTART_TIME')
            services.get_restart_files(restart_root, restart_time, self.RESTART_FILES)
        except Exception:
            logMsg = 'Error in call to get_restart_files()'
            self.services.exception(logMsg)
            raise

      # Get global configuration parameters
        try:
            self.plasma_state_file = services.get_config_param('CURRENT_STATE')
            self.eqdsk_file = services.get_config_param('CURRENT_EQDSK')
            self.torlh_log = os.path.join(workdir, 'log.torlh')
        except:
            logMsg = 'torlh restart: error in getting config parameters'
            self.services.exception(logMsg)
            raise 
            
        return 0

# ------------------------------------------------------------------------------
#
# Run TORLH with toricmode, inumin, and isol as defined in argument list
#
# ------------------------------------------------------------------------------

    def step(self, timeStamp, **kwargs):
        """Take a step for the torlh component.  Really a complete run."""
        print('\ntorlh.step() called')

        if (self.services == None):
            logMsg = 'Error in torlh: step (): No self.services'
            self.services.error(logMsg)
            raise Exception(logMsg)
        services = self.services
        workdir = services.get_working_dir()

      # Copy plasma state files over to working directory
        try:
            services.stage_state()
        except:
            logMsg = 'Error in call to stage_state()'
            self.services.exception(logMsg)
            raise 

      # Get input files
        try:
            services.stage_input_files(self.INPUT_FILES)
        except:
            logMsg = 'Error in call to stageInputFiles()'
            self.services.exception(logMsg)
            raise 

      # Copy machine.inp_<suffix> to generic file name -> machine.inp if there is
      # a suffix
        try:
            suffix = self.INPUT_SUFFIX
            have_suffix = True
        # If suffix is not empty put an underscore in front of it.
            if len(suffix) > 0:
                print('INPUT_SUFFIX = ', suffix)
                suffix = '_' + suffix
        # If suffix is empty you don't really have one
            else:
                have_suffix = False
        except:
            have_suffix = False
            pass

        # If there is a non-empty suffix, copy to generic filename
        if have_suffix:
            try:
                shutil.copyfile('machine.inp' + suffix, 'machine.inp')
            except IOError as xxx_todo_changeme1:
                (errno, strerror) = xxx_todo_changeme1.args
                print('Error copying file %s to %s' % ('machine.inp' + suffix,
                'machine.inp', strerror))
                logMsg = 'Error copying machine.inp_<suffix> -> machine.inp'
                services.exception(logMsg)
                raise 

        prepare_input = os.path.join(self.BIN_PATH, 'prepare_torlh_input_abr')
        process_output  = os.path.join(self.BIN_PATH, 'process_torlh_output_mcmd')

        zero_RF_LH_power = self.ZERO_LH_POWER_BIN
        torlh_bin = self.TORLH_BIN
        prepare_eqdsk  = self.GEQXPL_BIN

    # Get global configuration parameters
        cur_state_file = self.try_get_config_param(services,'CURRENT_STATE')
        cur_eqdsk_file = self.try_get_config_param(services,'CURRENT_EQDSK')
        cur_cql_file = self.try_get_config_param(services,'CURRENT_CQL')
        # enorm which is used here and in cql3d
        arg_enorm = 'None'
        arg_enorm = self.try_get_config_param(services,'ENORM', optional = True)

        torlh_log = os.path.join(workdir, 'log.torlh')
        cwd = os.getcwd()

# Check if LH power is zero (or effectively zero).  If true don't run torlh just
# run zero_RF_LH_power fortran code
        print('cur_state_file = ', cur_state_file)
#         ps = NetCDFFile(cur_state_file, 'r')
#         power_lh = ps.variables['power_lh'].getValue()[0]
#         ps.close()
        ps = Dataset(cur_state_file, 'r+', format = 'NETCDF3_CLASSIC')
        power_lh = ps.variables['power_lh'][0]
        ps.close()
        
        print('power = ', power_lh)
        if(-0.0001 < power_lh < 0.0001):
            print(zero_RF_LH_power)
            services.send_portal_event(event_type = 'COMPONENT_EVENT',\
              event_comment =  'running ' + zero_RF_LH_power)
            retcode = subprocess.call([zero_RF_LH_power, cur_state_file])
            if (retcode != 0):
                logMsg = 'Error executing ' + zero_RF_LH_power
                self.services.error(logMsg)
                raise Exception(logMsg)

            # N.B. zero_RF_LH_power does not produce a complete set of torlh output
            #      files.  This causes an error in stage_output_files().  To
            #      solve this we generate a dummy set of output files here with
            #      system call 'touch'
            for file in self.OUTPUT_FILES.split():
                subprocess.call(['touch', file])

# Check if LH power is negative.  If true don't run torlh just
# retain power from previous time step i.e. leave sources untouched in the state.
# However power_lh needs to be reset back to positive

        elif( power_lh < -0.02):
            print('continuing power from previous time step')
            ps = Dataset(cur_state_file, 'r+', format = 'NETCDF3_CLASSIC')
            ps.variables['power_lh'][0] = -power_lh
            ps.close()
# ------------------------------------------------------------------------------                

    # Or actually run torlh

        else:
            if not os.path.isfile(prepare_input):
                logMsg = 'Cannot find torlh prepare_input binary: ' + prepare_input
                self.services.error(logMsg)
                raise Exception(logMsg)

            # Call torlh prepare_input to generate torlh.inp

            arg_toric_Mode = kwargs.get('toric_Mode', 'toric')
            arg_isol_Mode = kwargs.get('isol_Mode', '1')           
            arg_inumin_Mode = kwargs.get('inumin_Mode', 'Maxwell')
            cmd_prepare_input = [prepare_input, cur_state_file, arg_toric_Mode,\
                      arg_inumin_Mode,arg_isol_Mode, str(arg_enorm)]
                      
            print('running = ', cmd_prepare_input)
            services.send_portal_event(event_type = 'COMPONENT_EVENT',\
              event_comment =  cmd_prepare_input)
            with open('log_prepare_torlh_input', 'w') as log_file:
                retcode = subprocess.call(cmd_prepare_input, stdout=log_file, stderr=subprocess.STDOUT)
            if (retcode != 0):
                logMsg = 'Error executing ' + prepare_input
                self.services.error(logMsg)
                raise Exception(logMsg)

            # Call xeqdsk_setup to generate eqdsk.out file
            cmd_eqdsk = [prepare_eqdsk, '@equigs_gen', '/g_filename='+cur_eqdsk_file,\
                                       '/equigs_filename=equigs.data']
            print('running', cmd_eqdsk)
            services.send_portal_event(event_type = 'COMPONENT_EVENT',\
              event_comment =  cmd_eqdsk)
            with open('log_geqxpl', 'w') as log_file:
                retcode = subprocess.call(cmd_eqdsk, stdout=log_file, stderr=subprocess.STDOUT)
            if (retcode != 0):
                logMsg = 'Error in call to prepare_eqdsk'
                self.services.error(logMsg)
                raise Exception(logMsg)

            # TORIC reads the distribution function from cql3d.nc
            if arg_inumin_Mode == 'nonMaxwell':
                require_new([cur_cql_file], 'CQL3D')
                if cur_cql_file != 'cql3d.nc':
                    shutil.copyfile(cur_cql_file, 'cql3d.nc')

            # Launch toric executable
            outputs = ['toric_sol.cdf', 'TORIC.cdf', 'du0u0_input']
            remove_old(outputs)
            print('arg_inumin_Mode = ', arg_inumin_Mode, '   toric processors = ', self.NPROC)
            run_task(self, self.NPROC, torlh_bin, torlh_log, timeout=float(self.TORLH_TIME_LIMIT),
                     tries=int(self.NUM_TORLH_TRIES))
            require_new(outputs, 'TORIC')

        # No process_output code yet, so no merge of a partial plasma state

      # Update plasma state files in plasma_state work directory
        try:
            services.update_state()
        except Exception:
            logMsg = 'Error in call to update_state()'
            self.services.exception(logMsg)
            raise 

      # Archive output files
        try:
            services.stage_output_files(timeStamp, self.OUTPUT_FILES)
        except:
            logMsg = 'Error in call to stage_output_files()'
            self.services.exception(logMsg)
            raise 

        return 0

# ------------------------------------------------------------------------------
#
# checkpoint function
# Saves plasma state files to restart directory
#
# ------------------------------------------------------------------------------

    def checkpoint(self, timestamp=0.0):
        print('RF_LH_torlh.checkpoint() called')
        services = self.services
        services.save_restart_files(timestamp, self.RESTART_FILES)


# ------------------------------------------------------------------------------
#
# FINALIZE function
# As of now it does nothing
#
# ------------------------------------------------------------------------------

    def finalize(self, timestamp=0.0):
        print('torlh.finalize() called')


# ------------------------------------------------------------------------------
#
# "Private"  methods
#
# ------------------------------------------------------------------------------

    def try_get_config_param(self, services, param_name, optional=False):

        try:
            value = services.get_config_param(param_name)
            print(param_name, ' = ', value)
        except Exception:
            if optional:
                print('config parameter ', param_name, ' not found')
                value = None
            else:
                message = 'required config parameter ', param_name, ' not found'
                print(message)
                services.exception(message)
                raise

        return value

    # Try to get component specific config parameter - wraps the exception handling
    def try_get_component_param(self, services, param_name, optional=False):

        if hasattr(self, param_name):
            value = getattr(self, param_name)
            print(param_name, ' = ', value)
        elif optional:
            print('optional config parameter ', param_name, ' not found')
            value = None
        else:
            message = 'required component config parameter ', param_name, ' not found'
            print(message)
            services.exception(message)
            raise

        return value
