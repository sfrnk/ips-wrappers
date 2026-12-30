"""
The input file of CQL3D: conversion for CQL3D Turbo, and the name of the output file.
"""
import re
import subprocess
import sys


def convert_cqlinput(component, filename='cqlinput'):
    """The prepare codes write all namelist variables of CompX CQL3D. CQL3D Turbo has removed some and
    stops at unknown names. Its script update_cqlinput.py takes them out or replaces them. Its path is
    the optional parameter CQLINPUT_UPDATER in the config section of the component."""
    script = getattr(component, 'CQLINPUT_UPDATER', '')
    if not script:
        return
    with open('log_update_cqlinput', 'w') as log:
        retcode = subprocess.call([sys.executable, script, filename, filename], stdout=log, stderr=subprocess.STDOUT)
    if retcode != 0:
        raise Exception('%s failed, see log_update_cqlinput' % script)


def cql3d_output_file(filename='cqlinput'):
    """CQL3D writes <mnemonic>.nc"""
    with open(filename) as f:
        text = re.sub(r'(?m)^\s*!.*$', '', f.read())
    found = re.search(r'''(?i)\bmnemonic\s*=\s*(['"])(.*?)\1''', text, re.S)
    name = ''.join(found[2].split()) if found else ''
    return (name or 'mnemonic') + '.nc'
