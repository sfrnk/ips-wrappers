#! /usr/bin/env python
"""
Test prepare_toric_input and prepare_cql3d_input alone, for all waves and species, with the plasma state of
finished runs. Takes a few seconds, no physics code runs.

  source env.ips.ubuntu; python tests/test_input_writers.py RUN [RUN ..]

RUN is the folder of a finished IPS run with TORIC and CQL3D. It must have the RF waves of the test in its
plasma state: runs with IC and LH test other cases.
"""
import glob
import os
import shutil
import subprocess
import sys
import tempfile

import f90nml
from netCDF4 import Dataset, chartostring

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'utilities'))
from fortran_programs import write_namelist

ELECTRON, failures = 'e', []


def text(value):
    """Strings of a namelist without the blanks at the end, arrays as one flat list"""
    if isinstance(value, list):
        return [y for x in value for y in (text(x) if isinstance(x, list) else [text(x)])]
    return value.strip() if isinstance(value, str) else value


def check(ok, text):
    print('  %-6s %s' % ('ok' if ok else 'FAILED', text))
    if not ok:
        failures.append(text)


def one(run, pattern):
    files = [f for f in glob.glob(os.path.join(run, pattern))]
    if not files:
        sys.exit('No %s in %s' % (pattern, run))
    return files[0]


class Case:
    """The inputs of both codes for one choice of waves and species"""

    def __init__(self, run, wave, specs, custom=None, rf_code='TORIC', **more):
        self.name = ' '.join(filter(None, (wave, rf_code, specs, custom)))
        common = {'cur_state_file': 'ips-state.nc'}
        toric = dict(common, arg_wave=wave, arg_specs=specs, arg_custom_specs=custom, arg_inumin_mode='nonMaxwell',
                     arg_enorm=2000., arg_nsurf_fp=50)
        cql3d = dict(common, wave=wave, specs=specs, custom_specs=custom, rf_code=rf_code, arg_enorm=2000.,
                     arg_nsurf_fp=50, nsteps=2, arg_deltat=1.e-3, **more)
        self.status, self.log = {}, {}
        with tempfile.TemporaryDirectory() as d:
            shutil.copy(one(run, 'work/plasma_state/*state.nc'), os.path.join(d, 'ips-state.nc'))
            shutil.copy(one(run, 'work/rf_*/machine.inp'), d)
            shutil.copy(one(run, 'work/fp_*/cqlinput_template'), os.path.join(d, 'cqlinput'))
            for code, values in (('toric', toric), ('cql3d', cql3d)):
                write_namelist(os.path.join(d, code + '_prepare.nml'), code + '_prepare_nml', values)
                p = subprocess.run([os.path.join(ROOT, 'ips-' + code, 'prepare_%s_input' % code)], cwd=d,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace')
                self.status[code], self.log[code] = p.returncode, p.stdout
                species = os.path.join(d, 'evolved_species.dat')
                if p.returncode == 0:
                    with open(species) as f:
                        setattr(self, code + '_species', [line.split() for line in f])
                    os.remove(species)
            if self.status['toric'] == 0:
                self.toric = f90nml.read(os.path.join(d, 'torica.inp'))
            if self.status['cql3d'] == 0:
                self.cql3d = f90nml.read(os.path.join(d, 'cqlinput_new'))

    def good(self, names):
        """Both codes agree on the species, and CQL3D has every species of the state once"""
        if self.status != {'toric': 0, 'cql3d': 0}:
            check(False, '%s: status %s' % (self.name, self.status))
            print('\n'.join(line for log in self.log.values() for line in log.split('\n') if 'STOP' in line))
            return
        setup, rf = self.cql3d['setup'], self.cql3d['rfsetup']
        got = [s[0] for s in self.cql3d_species]
        kspeci = text(setup['kspeci'])
        kspeci = list(zip(kspeci[::2], kspeci[1::2]))
        general = [k[0] for k in kspeci if k[1] == 'general']
        maxwell = [k[0] for k in kspeci if k[1] == 'maxwell']
        both = ELECTRON in names and len(names) > 1         # electrons and ions
        files = ['du0u0_input_%d' % (i + 1) for i in range(len(names))]
        problems = [problem for ok, problem in (
            (got == names, 'species %s instead of %s' % (got, names)),
            (self.toric_species == self.cql3d_species or self.name.split()[2] == 'CUSTOM' and
             [s[:2] for s in self.toric_species] == [s[:2] for s in self.cql3d_species], 'other species in TORIC'),
            (text([self.toric['qldinp']['ascii_name']])[:len(names)] == files, 'file names in TORIC'),
            (general == names and setup['ngen'] == len(names), 'general species %s' % general),
            (setup['nmax'] == len(maxwell) and not set(general) & set(maxwell), 'Maxwellian species %s' % maxwell),
            (setup['colmodl'] == 3, 'colmodl'),
            ((setup['tandem'].strip() == 'enabled') == both, 'tandem'),
            (names == [ELECTRON] or both == (self.toric['nonmaxinp']['velocity_normalization'] > 0.), 'velocities in TORIC'),
            (rf['nrdc'] == len(names) and text(rf['rdcfile'])[:len(names)] == files, 'coefficient files in CQL3D'),
            ((text(rf['rdcmod']), text(rf['urfmod']), text(rf['rdc_netcdf'])) == ('format1', 'disabled', 'all'), 'RF source'),
            (setup['nstop'] == 2 and abs(setup['dtr'] - 1.e-3) < 1.e-12, 'time step'),
        ) if not ok]
        check(not problems, '%s: %s%s' % (self.name, ' '.join(names), ''.join('; ' + p for p in problems)))

    def stops(self, message, code='toric'):
        check(self.status[code] == 1 and message in self.log[code], '%s: stops with "%s"' % (self.name, message))


def test(run):
    with Dataset(one(run, 'work/plasma_state/*state.nc')) as ps:
        names = [str(s).strip() for s in chartostring(ps['ALLA_name'][:])]
        a = [int(round(m/1.6726e-27)) for m in ps['m_ALLA'][:]]
        z = [int(round(q/1.6022e-19)) for q in ps['q_ALLA'][:]]
        types = list(ps['ALLA_type'][:])
        wave = 'IC' if 'power_IC' in ps.variables or 'power_ic' in ps.variables else 'LH'
    print('%s: %s, species %s' % (run, wave, ' '.join(names)))

    Case(run, 'HHFW', 'MIN').stops('HHFW is not implemented')
    Case(run, 'XX', 'MIN').stops('is unknown')
    Case(run, wave, 'NO').stops('is unknown')
    Case(run, wave, 'CUSTOM', 'Xx').stops('is not in the plasma state')
    Case(run, wave, 'CUSTOM').stops('needs CUSTOM_SPECS')
    Case(run, wave, 'E', rf_code='XX').stops('is unknown', 'cql3d')
    if wave == 'LH':
        Case(run, wave, 'E').good([ELECTRON])
        Case(run, wave, 'CUSTOM', 'E').good([ELECTRON])
        Case(run, wave, 'MIN').stops('only electrons')
        c = Case(run, wave, 'E', rf_code='GENRAY')
        rf = c.cql3d['rfsetup']
        check((text(rf['rdcmod']), text(rf['urfmod']), rf['nrdc']) == ('disabled', 'enabled', 0), c.name + ': rays instead of coefficients')
        return

    minority = types.index(5)
    pair = [i for i in range(1, len(names)) if types[i] == 1 and 2*z[i]*a[minority] == z[minority]*a[i]]
    m, short = names[minority], names[minority].split('_')[0]
    Case(run, wave, 'E').good([ELECTRON])
    Case(run, wave, 'MIN').good([m])
    Case(run, wave, 'min').good([m])
    Case(run, wave, 'CUSTOM', m).good([m])
    Case(run, wave, 'CUSTOM', short.lower()).good([m])
    Case(run, wave, 'E', rf_code='GENRAY').stops('only for WAVE = LH', 'cql3d')
    if not pair:
        Case(run, wave, 'MIN+').stops('no thermal ion with half the charge/mass')
        return
    p = names[pair[0]]
    both = Case(run, wave, 'MIN+')
    both.good([m, p])
    custom = Case(run, wave, 'CUSTOM', '%s, %s' % (short, p))
    custom.good([m, p])
    check(custom.toric == both.toric and custom.cql3d['rfsetup'] == both.cql3d['rfsetup'], 'CUSTOM gives the same as MIN+')
    Case(run, wave, 'CUSTOM', '%s %s' % (short, short)).stops('twice')
    Case(run, wave, 'MIN++').stops('ENORM_E', 'cql3d')
    Case(run, wave, 'MIN++', arg_enorm_e=100.).good([m, p, ELECTRON])
    Case(run, wave, 'CUSTOM', 'e %s' % short, arg_enorm_e=100.).good([m, ELECTRON])


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for folder in sys.argv[1:]:
        test(folder)
    print('%d failures' % len(failures))
    sys.exit(1 if failures else 0)
