"""
Run the small programs which prepare the input of a code and process its output, with a namelist as input.
"""
import os
import subprocess


def write_namelist(filename, group, values):
    """Write one Fortran namelist. Items of values which are None are left out: the program has the default"""
    def text(value):
        if isinstance(value, bool):
            return '.true.' if value else '.false.'
        if isinstance(value, str):
            return "'%s'" % value.replace("'", "''")
        if isinstance(value, (list, tuple)):
            return ', '.join(text(v) for v in value)
        return repr(value)

    with open(filename, 'w') as f:
        f.write('&%s\n' % group)
        for name, value in values.items():
            if value is not None:
                f.write(' %s = %s,\n' % (name, text(value)))
        f.write('/\n')


def run_program(component, command, logfile):
    """Run a serial program in the working directory. A name without a path is in BIN_PATH of the component.
    If it fails, the exception has its message, a line with STOP"""
    if isinstance(command, str):
        command = [command]
    if not os.path.dirname(command[0]):
        command = [os.path.join(component.BIN_PATH, command[0])] + command[1:]
    if not os.path.isfile(command[0]):
        raise Exception('Cannot find the program %s' % command[0])
    component.services.send_portal_event(event_type='COMPONENT_EVENT', event_comment=' '.join(command))
    with open(logfile, 'w') as log:
        status = subprocess.call(command, stdout=log, stderr=subprocess.STDOUT)
    if status != 0:
        with open(logfile, errors='replace') as log:
            reason = [line.strip() for line in log if 'STOP' in line]
        raise Exception('%s failed with status %d, see %s. %s' % (
            os.path.basename(command[0]), status, os.path.abspath(logfile), ' '.join(reason)))
