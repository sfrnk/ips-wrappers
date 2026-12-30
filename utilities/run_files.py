"""
Large files of an IPS run are stored once, in the results of the time step that made them. All other
places have links:

  file                     real copy                                          links
  distribution function    simulation_results/<t>/components/<FP component>   state folder, work folders,
  (netCDF file of CQL3D)                                                      restart/<t>
  other large output       simulation_results/<t>/components/<component>      work folder
  RF coefficients du0u0*   state folder, only the last ones                   work folders,
                                                                              restart/<t> (hard link)

The framework copies every file in STATE_FILES several times for each step, so these files must not be in
this list. Links are relative: the folder of a run can be moved.
"""
import fnmatch
import glob
import os
import shutil

from new_files import remove_old


def link(source, name):
    """name becomes a relative link to the real file behind source"""
    source, name = os.path.realpath(source), os.path.abspath(name)
    remove_old([name])
    os.symlink(os.path.relpath(source, os.path.realpath(os.path.dirname(name))), name)


def move(source, target):
    """Move a file. An old file with the name target is removed, not overwritten: other names (hard links)
    of the old file keep their content"""
    os.makedirs(os.path.dirname(os.path.abspath(target)), exist_ok=True)
    remove_old([target])
    shutil.move(source, target)


# Folders ---------------------------------------------------------------------------------------------

def state_file(component, name):
    return os.path.join(component.services.get_config_param('STATE_WORK_DIR'), name)


def in_state(component, pattern):
    """Names of the files in the state folder which fit the pattern"""
    return sorted(os.path.basename(f) for f in glob.glob(state_file(component, pattern)))


def results_dir(component, time_tag):
    return os.path.join(component.services.get_config_param('SIM_ROOT'), 'simulation_results', str(time_tag),
                        'components', component.services.full_comp_id)


def restart_dir(component, time_tag, root=None):
    return os.path.join(root or component.services.get_config_param('SIM_ROOT'), 'restart', '%.3f' % float(time_tag),
                        '_'.join([component.CLASS, component.SUB_CLASS, component.NAME]))


# State -----------------------------------------------------------------------------------------------

def check_state_files(component, names):
    """Old config files have the large files in STATE_FILES. The framework would copy them, and write through
    the links into the results of earlier steps"""
    listed = component.services.get_config_param('STATE_FILES').split()
    wrong = [f for f in listed for name in names if fnmatch.fnmatch(f, name)]
    if wrong:
        raise Exception('Remove %s from STATE_FILES in the config file: these files are shared with links, see '
                        'utilities/run_files.py' % ' '.join(sorted(set(wrong))))


def link_state(component, name, required=True):
    """Link a large file of the state folder into the working directory. False if there is none"""
    source = state_file(component, name)
    remove_old([name])
    if os.path.isfile(source) and os.path.getsize(source) > 0:
        link(source, name)
        return True
    if required:
        raise Exception('No file %s in the state folder. A broken link means that the results of the step before '
                        'were deleted' % source)
    return False


# Results ---------------------------------------------------------------------------------------------

def save_outputs(component, time_tag, large, skip=()):
    """Store the output of a step in simulation_results/<time_tag>. The files in the list large are moved, and
    the working directory has links to them. The others are those of OUTPUT_FILES in the config, without links
    and without the names in skip. If the results of this time exist, they are replaced"""
    services = component.services
    names = [f for pattern in component.OUTPUT_FILES.split() for f in sorted(glob.glob(pattern))]
    small = [f for f in dict.fromkeys(names) if os.path.isfile(f) and not os.path.islink(f) and f not in large
             and not any(fnmatch.fnmatch(f, s) for s in skip)]
    services.stage_output_files(time_tag, small, keep_old_files=False)
    folder = results_dir(component, time_tag)
    by_name = os.path.join(services.get_config_param('SIM_ROOT'), 'simulation_results', services.full_comp_id)
    for name in large:
        target = os.path.join(folder, name)
        move(name, target)
        link(target, name)
        base, ext = os.path.splitext(name)
        link(target, os.path.join(by_name, '%s_%s%s' % (base, time_tag, ext)))


# Checkpoint and restart ------------------------------------------------------------------------------

def checkpoint(component, time_tag, links=(), copies=()):
    """Large files of the state folder in a checkpoint: a link to the results for the names in links, a second
    name of the same file (or a copy, if this is on another disk) for those in copies"""
    if int(component.services.get_config_param('CHECKPOINT')['NUM_CHECKPOINT']) == 0:
        return
    folder = restart_dir(component, time_tag)
    os.makedirs(folder, exist_ok=True)
    for name in links:
        link(state_file(component, name), os.path.join(folder, name))
    for name in copies:
        source, target = os.path.realpath(state_file(component, name)), os.path.join(folder, name)
        remove_old([target])
        try:
            os.link(source, target)
        except OSError:
            shutil.copyfile(source, target)


def restore(component, patterns):
    """Put the large files of a checkpoint back into the state folder. Files from another run are copied, so
    that this run does not depend on it. Returns the names"""
    services = component.services
    folder = restart_dir(component, services.get_config_param('RESTART_TIME'), services.get_config_param('RESTART_ROOT'))
    root = os.path.realpath(services.get_config_param('SIM_ROOT'))
    found = []
    for source in sorted(f for p in patterns for f in glob.glob(os.path.join(folder, p))):
        name = os.path.basename(source)
        target = state_file(component, name)
        if not os.path.isfile(source):
            raise Exception('%s is a broken link: the results of the step before the checkpoint were deleted' % source)
        remove_old([target])
        real = os.path.realpath(source)
        if os.path.islink(source) and os.path.commonpath([real, root]) == root:
            link(real, target)
        else:
            shutil.copyfile(real, target)
        found.append(name)
    if not found:
        raise Exception('No %s in the checkpoint %s' % (' or '.join(patterns), folder))
    return found
