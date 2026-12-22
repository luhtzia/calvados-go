"""Interface stability of bound-dimer runs.

Per frame, for every run directory given:
  Q       fraction of the native inter-chain contacts that are formed; a contact
          (i, j, s) counts as formed in orientation A:i-B:j when the bead
          distance is < s + tol, and Q averages the two orientations
          (A:i-B:j and B:i-A:j) -- the same contacts the Go force uses
  d_com   distance between the two protomer centroids (nm, minimum image)
  rmsd_A, rmsd_B   bead RMSD of each protomer to the start (nm)

Writes <run>/dimer_timeseries.parquet and dimer_scan.png (all runs), and
prints one summary line per run.

    python analyse_dimer.py runs/PEI1C_dimer_*
    python analyse_dimer.py runs/*_dimer_* --skip-ns 10 --tol 0.15
"""
import os
from argparse import ArgumentParser

import matplotlib
import mdtraj as md
import numpy as np
import pandas as pd
import yaml

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def contacts_for(name):
    """Native contacts of the homotypic interface of `name` (from input/)."""
    spec = yaml.safe_load(open(os.path.join(HERE, 'input', 'go_interfaces.yaml')))
    for itf in spec['interfaces']:
        if itf['receptor'] == name and itf['ligand'] == name:
            return np.array([c[:3] for c in itf['contacts']], dtype=float)
    raise SystemExit(f'no {name} x {name} interface in input/go_interfaces.yaml')


def analyse(path, tol):
    cfg = yaml.safe_load(open(os.path.join(path, 'config.yaml')))
    comps = yaml.safe_load(open(os.path.join(path, 'components.yaml')))
    (name, sysdef), = comps['system'].items()
    assert sysdef['nmol'] == 2, 'analyse_dimer.py expects one dimer'
    dt_ns = cfg['wfreq'] * 0.01 / 1000.

    traj = md.load(os.path.join(path, f"{cfg['sysname']}.dcd"),
                   top=os.path.join(path, 'start.pdb'))
    ref = md.load(os.path.join(path, 'start.pdb'))
    n = traj.n_atoms // 2
    c = contacts_for(name)
    i, j, s = c[:, 0].astype(int) - 1, c[:, 1].astype(int) - 1, c[:, 2]
    pairs_ab = np.column_stack([i, n + j])
    pairs_ba = np.column_stack([n + i, j])
    d_ab = md.compute_distances(traj, pairs_ab, periodic=True)
    d_ba = md.compute_distances(traj, pairs_ba, periodic=True)
    q = 0.5 * ((d_ab < s + tol).mean(1) + (d_ba < s + tol).mean(1))

    box = traj.unitcell_lengths
    dv = traj.xyz[:, :n].mean(1) - traj.xyz[:, n:].mean(1)
    dv -= box * np.round(dv / box)
    d_com = np.linalg.norm(dv, axis=1)

    A, B = np.arange(n), np.arange(n, 2 * n)
    df = pd.DataFrame({
        'time_ns': np.arange(traj.n_frames) * dt_ns,
        'Q': q,
        'd_com': d_com,
        'rmsd_A': md.rmsd(traj, ref, atom_indices=A),
        'rmsd_B': md.rmsd(traj, ref, atom_indices=B),
    })
    df.to_parquet(os.path.join(path, 'dimer_timeseries.parquet'))
    eps = 0.
    if cfg.get('go_interfaces'):
        eps = yaml.safe_load(open(os.path.join(path, cfg['fgo_interfaces'])))['interfaces'][0]['eps']
    return name, eps, df


def main():
    p = ArgumentParser()
    p.add_argument('runs', nargs='+')
    p.add_argument('--tol', type=float, default=0.15, help='contact formed if r < s + tol (nm)')
    p.add_argument('--skip-ns', type=float, default=10., help='ignore the first ns in the summary')
    p.add_argument('--out', default=os.path.join(HERE, 'dimer_scan.png'))
    a = p.parse_args()

    results = []
    for path in sorted(a.runs):
        if not os.path.isfile(os.path.join(path, 'start.pdb')):
            continue
        name, eps, df = analyse(path, a.tol)
        results.append((os.path.basename(path.rstrip('/')), name, eps, df))
        w = df[df.time_ns >= a.skip_ns]
        print(f'{results[-1][0]:32s} {df.time_ns.iloc[-1]:7.1f} ns  '
              f'Q {w.Q.mean():.2f} (min {w.Q.min():.2f})  '
              f'frames Q<0.2: {100 * (w.Q < 0.2).mean():5.1f} %  '
              f'd_com {w.d_com.mean():.2f} nm (max {w.d_com.max():.2f})  '
              f'rmsd A/B {w.rmsd_A.mean():.2f}/{w.rmsd_B.mean():.2f} nm')
    if not results:
        raise SystemExit('no bound-dimer runs found')

    names = sorted({r[1] for r in results})
    fig, axes = plt.subplots(3, len(names), figsize=(5.5 * len(names), 7.5),
                             sharex=True, squeeze=False, constrained_layout=True)
    cmap = plt.get_cmap('viridis')
    for col, name in enumerate(names):
        runs = sorted([r for r in results if r[1] == name], key=lambda r: r[2])
        epsmax = max(r[2] for r in runs) or 1.
        for label, _, eps, df in runs:
            color = 'grey' if eps == 0 else cmap(0.15 + 0.7 * eps / epsmax)
            lab = 'no inter-chain Go' if eps == 0 else f'eps {eps:g} kJ/mol'
            axes[0, col].plot(df.time_ns, df.Q, color=color, lw=0.8, label=lab)
            axes[1, col].plot(df.time_ns, df.d_com, color=color, lw=0.8)
            axes[2, col].plot(df.time_ns, 0.5 * (df.rmsd_A + df.rmsd_B), color=color, lw=0.8)
        axes[0, col].set_title(f'{name} dimer')
        axes[0, col].set_ylim(0, 1)
        axes[0, col].legend(fontsize=8, frameon=False)
        axes[2, col].set_xlabel('time (ns)')
    axes[0, 0].set_ylabel(f'Q interface (r < s + {a.tol:g} nm)')
    axes[1, 0].set_ylabel('protomer distance (nm)')
    axes[2, 0].set_ylabel('protomer RMSD to start (nm)')
    fig.savefig(a.out, dpi=150)
    print('figure:', a.out)


if __name__ == '__main__':
    main()
