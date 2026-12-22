"""Write config.yaml + components.yaml (+ go_interfaces.yaml, start.pdb) for one run.

Intra-chain:  CALVADOS 3 Go restraints on each folded construct
              (restraint_type = go, scaled by pLDDT and PAE).
Inter-chain:  breakable Go contacts (calvados.go_interfaces, between chains only):
              PEI1C x PEI1C and PEI2C x PEI2C, no PEI1C x PEI2C.

Two kinds of run:

  bound dimer test   python prepare.py --dimer PEI1C --eps 0.9
                     one dimer started in the AlphaFold dimer pose
  mixed box          python prepare.py --n1 10 --n2 10 --box 40 --eps 0.9
                     copies placed at random

--eps sets the well depth of every inter-chain contact (kJ/mol); --eps 0
switches the inter-chain Go off (control). The run directory gets its own
go_interfaces.yaml, so runs with different eps do not share a file.
"""
import os
from argparse import ArgumentParser

import numpy as np
import yaml

from calvados.cfg import Components, Config

HERE = os.path.dirname(os.path.abspath(__file__))
INPUT = os.path.join(HERE, 'input')
NRES = {'PEI1C': 259, 'PEI2C': 270}


def write_go_interfaces(path, eps, present):
    """Copy the interfaces whose components are all in the system, with depth eps.

    Returns the number of interfaces written (0 = no inter-chain Go possible).
    """
    spec = yaml.safe_load(open(os.path.join(INPUT, 'go_interfaces.yaml')))
    spec['interfaces'] = [itf for itf in spec['interfaces']
                          if itf['receptor'] in present and itf['ligand'] in present]
    for itf in spec['interfaces']:
        itf['eps'] = eps
        itf['contacts'] = [c[:3] for c in itf['contacts']]    # drop per-contact eps
    if spec['interfaces']:
        with open(os.path.join(path, 'go_interfaces.yaml'), 'w') as f:
            f.write(f'# input/go_interfaces.yaml, interfaces of {sorted(present)}, '
                    f'eps = {eps} kJ/mol (prepare.py)\n')
            yaml.safe_dump(spec, f, sort_keys=False, default_flow_style=None, width=100)
    return len(spec['interfaces'])


def write_start(path, name, box):
    """Bound dimer, centred in the box, as start.pdb (coordinates in Angstrom)."""
    lines = [l for l in open(os.path.join(INPUT, f'{name}_dimer_cg.pdb')) if l.startswith('ATOM')]
    x = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
    x += 10. * np.array(box) / 2. - x.mean(0)
    with open(os.path.join(path, 'start.pdb'), 'w') as f:
        f.write('CRYST1{:9.3f}{:9.3f}{:9.3f}  90.00  90.00  90.00 P 1           1\n'.format(
            *(10. * np.array(box))))
        for l, xi in zip(lines, x):
            f.write(f'{l[:30]}{xi[0]:8.3f}{xi[1]:8.3f}{xi[2]:8.3f}{l[54:]}')
        f.write('END\n')


def main():
    p = ArgumentParser()
    p.add_argument('--dimer', choices=sorted(NRES), help='bound-dimer test of this construct')
    p.add_argument('--n1', type=int, default=10, help='PEI1C copies (mixed box)')
    p.add_argument('--n2', type=int, default=10, help='PEI2C copies (mixed box)')
    p.add_argument('--eps', type=float, default=0.9, help='inter-chain Go depth, kJ/mol; 0 = off')
    p.add_argument('--box', type=float, default=30., help='cubic box edge, nm')
    p.add_argument('--ns', type=float, default=100., help='simulation time, ns')
    p.add_argument('--nsave', type=int, default=10000, help='steps per frame (1 step = 10 fs)')
    p.add_argument('--temp', type=float, default=293.)
    p.add_argument('--ionic', type=float, default=0.15)
    p.add_argument('--pH', type=float, default=7.5)
    p.add_argument('--replica', type=int, default=0)
    p.add_argument('--platform', default='CUDA', choices=['CPU', 'CUDA'])
    p.add_argument('--threads', type=int, default=1, help='CPU threads')
    p.add_argument('--outdir', default=os.path.join(HERE, 'runs'))
    a = p.parse_args()

    go = a.eps > 0
    tag = f'eps{a.eps:g}' if go else 'nogo'
    if a.dimer:
        counts = {a.dimer: 2}
        sysname = f'{a.dimer}_dimer_{tag}_r{a.replica}'
    else:
        counts = {'PEI1C': a.n1, 'PEI2C': a.n2}
        sysname = f'mix_n1-{a.n1}_n2-{a.n2}_{tag}_r{a.replica}'
    path = os.path.join(a.outdir, sysname)
    os.makedirs(path, exist_ok=True)

    if a.dimer:
        write_start(path, a.dimer, [a.box] * 3)
        start = dict(restart='pdb', frestart='start.pdb')
    else:
        start = dict(restart='checkpoint', frestart='restart.chk')
    if go:
        present = {name for name, n in counts.items() if n}
        if not write_go_interfaces(path, a.eps, present):
            raise SystemExit(f'no inter-chain Go interface among {sorted(present)}; use --eps 0')

    config = Config(
        sysname=sysname,
        box=[a.box] * 3,
        temp=a.temp,
        ionic=a.ionic,
        pH=a.pH,
        topol='random',
        wfreq=a.nsave,
        steps=int(a.ns * 1000 / 0.01),
        platform=a.platform,
        threads=a.threads,
        random_number_seed=1000 + a.replica,
        verbose=True,
        go_interfaces=go,
        fgo_interfaces='go_interfaces.yaml',
        **start,
    )
    config.write(path, name='config.yaml')

    components = Components(
        molecule_type='protein',
        charge_termini='both',
        fresidues=os.path.join(INPUT, 'residues_CALVADOS3.csv'),
        pdb_folder=INPUT,          # <name>.pdb and <name>.json (PAE)
        restraint=True,
        restraint_type='go',       # CALVADOS 3 intra-chain Go, pLDDT/PAE scaled
        colabfold=1,               # PAE json format written by make_inputs.py
        use_com=True,
    )
    for name, n in counts.items():
        if n:
            components.add(name=name, nmol=n)
    components.write(path, name='components.yaml')
    print(path)


if __name__ == '__main__':
    main()
