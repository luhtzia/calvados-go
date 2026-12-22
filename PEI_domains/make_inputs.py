"""Build the CALVADOS inputs for the PEI1C / PEI2C domain example.

Sources (read only):
  dimers/PEI1C_PEI1C_75a5b.pdb, dimers/PEI2C_PEI2C_16468.pdb
        AlphaFold homodimer models, two identical chains A and B
  go_dimers_2021_snakeoil2/{L,N}/molecule_*_B_nonbond_params_go_mono.itp
        Snake Oil multichain Martini Go: the INTER (C) section lists the
        inter-chain Go contacts that were simulated in Martini
  AF_structures/PEI{1,2}_*/..._predicted_aligned_error_v1.json
        PAE of the full-length ColabFold monomers; PEI1C = PEI1 6-264 and
        PEI2C = PEI2 21-290, so the construct PAE is a block of it

Writes into input/:
  PEI1C.pdb, PEI2C.pdb      chain A of each dimer model (pLDDT kept in B-factor)
  PEI1C.json, PEI2C.json    PAE block, ColabFold format (colabfold = 1)
  PEI1C_dimer_cg.pdb, ...   residue centres of mass of the dimer model (bound start)
  go_interfaces.yaml        PEI1C x PEI1C and PEI2C x PEI2C inter-chain contacts

Native distances s are residue centre-of-mass distances between chain A and
chain B of the dimer model -- the positions CALVADOS beads have with
use_com = True -- averaged over the two mirror orientations (A:i-B:j and
B:i-A:j), and floored at 2^(1/6)*sigma_ij so the well minimum is not inside
the Ashbaugh-Hatch repulsion. No PEI1C x PEI2C interface: the Martini model
had none.
"""
import csv
import glob
import hashlib
import json
import os
import re

import numpy as np
import yaml

SRC = '/home/lucia/Documents/code/r08/GMX_models/inputs/PEI1_PEI2'
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'input')

EPS = 0.9          # kJ/mol per contact -- placeholder, calibrate (see README)

SYSTEMS = [
    # name, dimer model, Snake Oil molecule, AF monomer folder, first, last residue in monomer
    ('PEI1C', 'dimers/PEI1C_PEI1C_75a5b.pdb', 'L', 'AF_structures/PEI1_07d79', 6, 264),
    ('PEI2C', 'dimers/PEI2C_PEI2C_16468.pdb', 'N', 'AF_structures/PEI2_cd323', 21, 290),
]
MASS = {'C': 12.011, 'N': 14.007, 'O': 15.999, 'S': 32.06, 'H': 1.008}


def md5(path):
    return hashlib.md5(open(path, 'rb').read()).hexdigest()


def read_chains(pdb):
    """{chain: {resnum: (resname, [atom lines], COM in nm)}}"""
    atoms = {}
    for line in open(pdb):
        if not line.startswith('ATOM'):
            continue
        ch, ri = line[21], int(line[22:26])
        atoms.setdefault(ch, {}).setdefault(ri, []).append(line)
    out = {}
    for ch, res in atoms.items():
        out[ch] = {}
        for ri, lines in res.items():
            el = [(l[76:78].strip() or l[12:16].strip()[0]) for l in lines]
            m = np.array([MASS[e] for e in el])
            x = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
            out[ch][ri] = (lines[0][17:20], lines, (m[:, None] * x).sum(0) / m.sum() / 10.)
    return out


def snakeoil_inter(mol):
    """Inter-chain (C section) pairs: [(i, j, martini_distance_nm)]."""
    f = f'{SRC}/go_dimers_2021_snakeoil2/{mol}/molecule_{mol}_B_nonbond_params_go_mono.itp'
    pairs = []
    for line in open(f):
        m = re.match(rf'\s*molecule_{mol}_C(\d+)\s+molecule_{mol}_C(\d+)\s', line)
        if m:
            pairs.append((int(m.group(1)), int(m.group(2)), float(line.split(';')[1].split()[2])))
    return f, pairs


def sigmas():
    with open(os.path.join(OUT, 'residues_CALVADOS3.csv')) as f:
        return {r['three']: float(r['sigmas']) for r in csv.DictReader(f)}


def main():
    sig = sigmas()
    spec = {
        'well': 'gauss',
        'width': 0.30,
        'cutoff': 2.0,
        'between_chains_only': True,
        'interfaces': [],
    }
    provenance = []
    for name, dimer, mol, afdir, lo, hi in SYSTEMS:
        pdb = f'{SRC}/{dimer}'
        chains = read_chains(pdb)
        A, B = chains['A'], chains['B']
        n = len(A)
        assert sorted(A) == list(range(1, n + 1)) and [A[r][0] for r in A] == [B[r][0] for r in B]
        assert n == hi - lo + 1

        # monomer structure: chain A, as is
        with open(os.path.join(OUT, f'{name}.pdb'), 'w') as f:
            for r in sorted(A):
                f.writelines(l[:21] + 'A' + l[22:] for l in A[r][1])
            f.write('END\n')

        # bound dimer start: one bead per residue at its centre of mass, chain A then B
        with open(os.path.join(OUT, f'{name}_dimer_cg.pdb'), 'w') as f:
            k = 0
            for ch, res in (('A', A), ('B', B)):
                for r in sorted(res):
                    k += 1
                    x = res[r][2] * 10.
                    f.write(f'ATOM  {k:5d}  CA  {res[r][0]} {ch}{r:4d}    '
                            f'{x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}  1.00  0.00           C\n')
            f.write('END\n')

        # PAE block of the full-length monomer
        fpae = glob.glob(f'{SRC}/{afdir}/*_predicted_aligned_error_v1.json')[0]
        pae = np.array(json.load(open(fpae))['predicted_aligned_error'])[lo - 1:hi, lo - 1:hi]
        with open(os.path.join(OUT, f'{name}.json'), 'w') as f:
            json.dump({'predicted_aligned_error': pae.round(2).tolist(),
                       'max_predicted_aligned_error': 31.75}, f)

        # inter-chain contacts
        fgo, pairs = snakeoil_inter(mol)
        merged, lifted, asym = {}, 0, []
        for i, j, d_martini in pairs:
            key = (min(i, j), max(i, j))
            if key in merged:
                continue
            d1 = np.linalg.norm(A[i][2] - B[j][2])
            d2 = np.linalg.norm(B[i][2] - A[j][2])
            asym.append(abs(d1 - d2))
            s = 0.5 * (d1 + d2)
            smin = 2 ** (1 / 6) * 0.5 * (sig[A[i][0]] + sig[A[j][0]])
            if s < smin:
                s, lifted = smin, lifted + 1
            merged[key] = [i, j, round(float(s), 4)]
        contacts = sorted(merged.values())
        spec['interfaces'].append({
            'name': f'{name}_{name}',
            'receptor': name,
            'ligand': name,
            'nres_receptor': None,
            'nres_ligand': None,
            'eps': EPS,
            'contacts': contacts,
        })
        s = np.array([c[2] for c in contacts])
        print(f'{name}: {n} residues, PAE block {lo}-{hi} of {os.path.basename(fpae)}')
        print(f'   Snake Oil inter pairs {len(pairs)} -> {len(contacts)} unique contacts '
              f'(mirror duplicates merged), {lifted} lifted to 2^(1/6) sigma_ij')
        print(f'   s = {s.min():.3f}-{s.max():.3f} nm (median {np.median(s):.3f}); '
              f'A:i-B:j vs B:i-A:j differ by median {np.median(asym):.3f}, max {max(asym):.3f} nm; '
              f'sum eps = {EPS * len(contacts):.1f} kJ/mol')
        provenance += [f'{os.path.relpath(p, SRC)}  md5 {md5(p)}' for p in (pdb, fgo, fpae)]

    header = ('# Inter-chain Go contacts for calvados.go_interfaces, written by make_inputs.py\n'
              '# contacts: [i, j, s_nm], 1-based residue numbers of the construct\n'
              f'# eps = {EPS} kJ/mol per contact is a placeholder -- calibrate before production\n'
              '# sources (relative to ' + SRC + '):\n'
              + ''.join(f'#   {p}\n' for p in provenance))
    with open(os.path.join(OUT, 'go_interfaces.yaml'), 'w') as f:
        f.write(header)
        yaml.safe_dump(spec, f, sort_keys=False, default_flow_style=None, width=100)


if __name__ == '__main__':
    main()
