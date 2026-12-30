#! /usr/bin/env python
"""
Radial profiles of the absorbed RF power density in TORIC and in CQL3D, for an IPS run that iterates them.

  plot_power_profiles.py RUN                    last CQL3D step, writes RUN/power_profiles.png
  plot_power_profiles.py RUN -t 0 5 10          a row of plots for each of these times (ms, start of the step)
  plot_power_profiles.py RUN --log              logarithmic, shows the absorption far from the resonance
  plot_power_profiles.py RUN --all              also the species that only TORIC has
  plot_power_profiles.py RUN -o x.pdf --show    other file, and a window

RUN is the directory with simulation_results. In the folder of a time are the TORIC run with the distribution
functions of this time, and the CQL3D step that starts there with the diffusion coefficients of this TORIC run.
These two are compared. --after takes the TORIC run after the CQL3D step, which has its distribution functions.

TORIC: power density per absorbed power times PWTOT of torica.inp, the power of the coefficients. Ions:
fundamental and second harmonic. CQL3D: powers(*,5,k), at the last time of the file.
"""

import argparse
import glob
import os
import re
import sys

import numpy as np
from netCDF4 import Dataset

M_P = 1.6726e-24                                             # g
COLORS = {'TORIC': '#257de0', 'CQL3D': '#f47230'}            # a pair that color-blind readers can tell apart
INK, INK2, GRID = '#191919', '#666666', '#e4e4e4'
ELECTRON = (0, -1)                                           # key of a species: (mass number, charge)
NAMES = {ELECTRON: 'Electrons', (1, 1): 'H', (2, 1): 'D', (3, 1): 'T', (3, 2): 'He3', (4, 2): 'He4'}


def find(run, t, pattern, name):
    """The file of a component in simulation_results/<t>, None if it is not there"""
    files = glob.glob(os.path.join(run, 'simulation_results', '%.3f' % t, 'components', pattern, name))
    return files[0] if files else None


def times(run):
    """Times of the results in ms"""
    names = [os.path.basename(d) for d in glob.glob(os.path.join(run, 'simulation_results', '*'))]
    return sorted(float(n) for n in names if re.fullmatch(r'\d+\.\d{3}', n))


def read_toric(fn):
    """{species: (rho_tor, W/cm^3, MW)}"""
    d = os.path.dirname(fn)
    with open(os.path.join(d, 'torica.inp'), errors='replace') as f:
        m = re.search(r'(?i)\bPWTOT\s*=\s*([-+.\dED]+)', f.read())
    if not m:
        sys.exit('No PWTOT in %s/torica.inp' % d)
    pwtot = float(m[1].upper().replace('D', 'E'))/1e6        # MW
    with Dataset(os.path.join(d, 'TORIC.cdf')) as nc:
        pol, tor = nc['rho_pol'][:], nc['rho_tor'][:]
    with Dataset(fn) as nc:
        rho = np.asarray(nc['psi_mesh'][:]); inside = rho <= 1.
        volume = nc['specif_volume'][:]*(rho[1] - rho[0])    # m^3
        ions = nc['pow_prof_ICfund_ions'][:] + nc['pow_prof_ICharm_ions'][:]
        dens = {ELECTRON: nc['pow_prof_tot_elec'][:]}
        for i, (a, z) in enumerate(zip(nc['atomic_masses'][:], nc['atomic_charges'][:])):
            key = int(round(float(a))), int(round(float(z)))
            dens[key] = dens.get(key, 0.) + ions[:, i]
    x = np.interp(rho[inside], pol, tor)
    return {k: (x, np.asarray(p[inside])*pwtot, float((p*volume)[inside].sum())*pwtot) for k, p in dens.items()}


def read_cql3d(fn):
    """{species: (rho, W/cm^3, MW)} for the general species, and the time"""
    out = {}
    with Dataset(fn) as nc:
        if 'radcoord' in nc.variables:
            coord = b''.join(np.ma.filled(nc['radcoord'][:], b' ').ravel()).decode().strip()
            if coord != 'sqtorflx':
                print('Warning: radcoord="%s" in CQL3D, the abscissa of TORIC is the toroidal flux' % coord)
        rho, volume, power = nc['rya'][:], nc['dvol'][:], nc['powers'][-1]
        if np.ma.count_masked(power):
            sys.exit('%s has no complete last time step' % fn)
        for k in range(power.shape[0]):
            z = int(round(float(nc['bnumb'][k])))
            key = ELECTRON if z < 0 else (int(round(float(nc['fmass'][k])/M_P)), z)
            out[key] = np.asarray(rho), np.asarray(power[k, 4]), float((power[k, 4]*volume).sum())/1e6
        return out, float(nc['time'][-1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run', help='directory of the IPS run')
    ap.add_argument('-t', '--times', type=float, nargs='+', help='ms, default: the last CQL3D step')
    ap.add_argument('--after', action='store_true', help='compare with the TORIC run after the CQL3D step')
    ap.add_argument('--all', action='store_true', help='also species that CQL3D does not evolve')
    ap.add_argument('--log', action='store_true', help='logarithmic power density, 4 decades')
    ap.add_argument('-o', '--output', help='png, pdf or svg. Default: power_profiles.png in the run directory')
    ap.add_argument('--show', action='store_true', help='open a window')
    opt = ap.parse_args()

    folders = times(opt.run)
    there = [t for t in folders if find(opt.run, t, 'fp__cql3d_*', 'cql3d.nc')]
    if not there:
        sys.exit('No results of CQL3D in %s/simulation_results' % opt.run)
    rows = []
    for t in opt.times or there[-1:]:
        t = round(t, 3)
        if t not in there:
            sys.exit('No CQL3D step starts at %.3f ms. There are: %s' % (t, ', '.join('%.3f' % x for x in there)))
        later = [x for x in folders if x > t]
        t_toric = (later[0] if later else None) if opt.after else t
        toric = None if t_toric is None else find(opt.run, t_toric, 'rf_*toric_*', 'toric_sol.cdf')
        if not toric:
            sys.exit('No toric_sol.cdf for the CQL3D step from %.3f ms' % t)
        c, length = read_cql3d(find(opt.run, t, 'fp__cql3d_*', 'cql3d.nc'))
        rows.append(('%.3f - %.3f' % (t, t + 1.e3*length), t_toric, read_toric(toric), c))

    species = list(dict.fromkeys(k for r in rows for k in r[3]))
    if opt.all:
        species += [k for k in rows[0][2] if k not in species]
    name = lambda k: NAMES.get(k, 'A=%d, Z=%d' % k)
    print('%-20s %-10s %10s %10s %8s' % ('CQL3D step (ms)', 'species', 'TORIC MW', 'CQL3D MW', 'ratio'))
    for step, _, t, c in rows:
        for k in species:
            a, b = t[k][2] if k in t else None, c[k][2] if k in c else None
            print('%-20s %-10s %10s %10s %8s' % (step, name(k), '-' if a is None else '%.3f' % a, '-' if b is None else '%.3f' % b,
                                                 '%.3f' % (b/a) if a and b is not None else '-'))

    import matplotlib
    if not opt.show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 10, 'text.color': INK, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                         'axes.edgecolor': GRID, 'axes.spines.top': False, 'axes.spines.right': False,
                         'lines.solid_joinstyle': 'round', 'lines.solid_capstyle': 'round', 'svg.fonttype': 'none'})
    cells = [(r, k) for r in rows for k in species]
    nc = len(species) if len(rows) > 1 else min(len(species), 4)     # many species of one time: several rows
    nr = -(-len(cells)//nc)
    height = 3.3*nr + .9
    fig, axes = plt.subplots(nr, nc, figsize=(max(4.6*nc, 6.), height), squeeze=False)
    for ax in axes.flat[len(cells):]:
        ax.set_visible(False)
    for n, (ax, ((step, _, t, c), k)) in enumerate(zip(axes.flat, cells)):
        power = []
        for code, data in (('TORIC', t), ('CQL3D', c)):
            if k in data:
                x, p, mw = data[k]
                ax.plot(x, np.where(p > 0., p, np.nan) if opt.log else p, color=COLORS[code], lw=2, zorder=3)
                power.append('%s %.3g MW' % (code, mw))
        ax.set_title('%s\n' % name(k), loc='left', fontsize=11, fontweight='bold', color=INK)
        ax.text(0., 1.02, '%s ms:  %s' % (step, ',  '.join(power)), transform=ax.transAxes, color=INK2, fontsize=9, va='bottom')
        ax.grid(color=GRID, lw=.8); ax.set_axisbelow(True); ax.tick_params(length=0)
        ax.set_xlim(0., 1.)
        values = [d[k][1] for r in rows for d in r[2:4] if k in d]   # the same range at all times
        top = max(np.nanmax(v) for v in values)
        if opt.log and top > 0.:
            ax.set_yscale('log'); ax.set_ylim(top*1e-4, top*2.)
        elif top > 0.:
            ax.set_ylim(min(0., min(np.nanmin(v) for v in values)), top*1.06)
        if n + nc >= len(cells):
            ax.set_xlabel('ρ (square root of the normalized toroidal flux)')
        if n % nc == 0:
            ax.set_ylabel('Absorbed RF power (W/cm³)')
    source = 'TORIC after the CQL3D step, with its distribution functions' if opt.after else \
        'TORIC at the start of the CQL3D step, which made its coefficients'
    fig.legend([plt.Line2D([], [], color=COLORS[c], lw=2) for c in COLORS], list(COLORS), loc='upper right', ncol=2, frameon=False,
               bbox_to_anchor=(.995, 1.), labelcolor=INK)
    fig.text(.012, 1 - .1/height, os.path.basename(os.path.abspath(opt.run)), fontsize=12, fontweight='bold', va='top')
    fig.text(.012, 1 - .36/height, source, fontsize=9, color=INK2, va='top')
    fig.tight_layout(rect=(0, 0, 1, 1 - .55/height))
    out = opt.output or os.path.join(opt.run, 'power_profiles.png')
    fig.savefig(out, dpi=150, facecolor='white')
    print('Written:', out)
    if opt.show:
        plt.show()


if __name__ == '__main__':
    main()
