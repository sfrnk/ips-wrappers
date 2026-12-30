"""
How the physics codes are launched, from optional parameters in the config section of a component:

  NPPN            processes per node (default: NPROC, but not more than CORES_PER_NODE)
  CORES_PER_NODE  physical cores per node (default: 128, a CPU node of Perlmutter)
  LAUNCH_ARGS     further arguments of srun or mpirun, for example
                  --bind-to core -x OMP_NUM_THREADS=1
                  With mpirun the framework ignores task_cpp and sets no OpenMP variables, so that
                  binding and threads have to be given here.
"""


def launch_options(component, nproc, nppn=None):
    """Keywords for services.launch_task. The task gets whole nodes."""
    cores = int(getattr(component, 'CORES_PER_NODE', 128))
    if nppn is None:
        nppn = getattr(component, 'NPPN', min(int(nproc), cores))
    options = {'whole_nodes': True, 'task_ppn': int(nppn),
               'task_cpp': max(2*(cores//int(nppn)), 1)}        # srun counts hyperthreads
    extra = getattr(component, 'LAUNCH_ARGS', '')
    if not isinstance(extra, str):      # a value with commas is a list
        extra = ','.join(extra)
    if extra.split():
        options['launch_cmd_extra_args'] = ' '.join(extra.split())
    return options


def run_task(component, nproc, binary, logfile, nppn=None, timeout=-1, tries=1):
    """Launch binary in the working directory and wait for it. A run that fails or needs more than
    timeout seconds (-1: no limit) is repeated until it was tried 'tries' times."""
    services = component.services
    for i in range(tries):
        task_id = services.launch_task(nproc, services.get_working_dir(), binary, logfile=logfile,
                                       **launch_options(component, nproc, nppn))
        retcode = services.wait_task(task_id, timeout=timeout, delay=1.0)
        if retcode == 0:
            return
        services.error('%s failed with status %s, try %d of %d, see %s', binary, retcode, i + 1, tries, logfile)
    raise Exception('%s failed with status %s, see %s' % (binary, retcode, logfile))
