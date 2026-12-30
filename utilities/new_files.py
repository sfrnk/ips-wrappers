"""
Check that a code really wrote its output. Some codes end with status 0 after an error, and the working
directory still has the files of the previous iteration.
"""
import os


def remove_old(names):
    """Remove the files of the previous run, before the launch"""
    for name in names:
        if os.path.lexists(name):
            os.remove(name)


def require_new(names, code):
    """Stop if a file is missing or empty, after the run"""
    bad = [name for name in names if not (os.path.isfile(name) and os.path.getsize(name) > 0)]
    if bad:
        raise Exception('%s did not write %s' % (code, ', '.join(bad)))
