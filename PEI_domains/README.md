# PEI1C / PEI2C in CALVADOS 3 with inter-chain Go contacts

The CALVADOS counterpart of the Snake Oil multichain Martini Go dimers in
`GMX_models/inputs/PEI1_PEI2/go_dimers_2021_snakeoil2` (L = PEI1C, N = PEI2C).
Folded constructs only: PEI1C = PEI1 6–264 (259 res), PEI2C = PEI2 21–290 (270 res).

Needs CALVADOS with the `go-interfaces` patch — see `../README.md` (`setup.sh`).

## Files

| file | what |
|---|---|
| `make_inputs.py` | builds `input/` from the local source files (already done, output committed) |
| `prepare.py` | one run directory: `--dimer PEI1C\|PEI2C` (bound start) or `--n1/--n2` (mixed box); `--eps 0` = no inter-chain Go |
| `dry_run.py` | builds the system, prints the energy per force, no MD |
| `run_scan.sh` | bound-dimer scan (both dimers × ε), then `analyse_dimer.py` |
| `analyse_dimer.py` | Q, protomer distance, RMSD per frame → parquet + `dimer_scan.png` |

## Run

```bash
python prepare.py --dimer PEI1C --eps 0.9 --ns 100              # bound dimer
python prepare.py --n1 10 --n2 10 --box 40 --eps 0.9 --ns 100   # mixed box
python dry_run.py --path runs/PEI1C_dimer_eps0.9_r0
python runs/PEI1C_dimer_eps0.9_r0/run.py --path runs/PEI1C_dimer_eps0.9_r0
```

## Model

| | Martini (Snake Oil) | here |
|---|---|---|
| intra-chain | OV + rCSU contacts, ε = 12 kJ/mol (A/B sites) | CALVADOS 3 Go restraints: all bead pairs < 0.9 nm, k_go = 15 kJ/mol scaled by pLDDT and PAE |
| inter-chain PEI1C×PEI1C | 51 contacts, ε = 6 kJ/mol (C sites), backbone LJ removed (D sites) | the same 51 residue pairs, Gaussian well, ε = 0.9 kJ/mol, between chains only |
| inter-chain PEI2C×PEI2C | 61 contacts, ε = 6 | the same 61 pairs, ε = 0.9 |
| PEI1C×PEI2C | none (not possible in the oligomer script) | none |

Inter-chain native distances *s* are residue centre-of-mass distances between
chain A and B of the AlphaFold dimer (the CALVADOS bead positions with
`use_com: true`), averaged over the two mirror orientations (they differ by
≤ 0.013 nm) and floored at 2^(1/6)·σᵢⱼ. The floor lifts 28 of 51 (PEI1C) and
32 of 61 (PEI2C) contacts: centre-of-mass pairs in the interface sit closer
than the Ashbaugh–Hatch contact distance, and a well inside the repulsion
cannot be reached.

## Inputs (`input/`, all written by `make_inputs.py`)

- `PEI1C.pdb`, `PEI2C.pdb` — chain A of the AlphaFold homodimer models, pLDDT in the B-factor
- `PEI1C.json`, `PEI2C.json` — PAE block cut from the full-length ColabFold *monomer* PAE
  (the dimer models have no PAE file)
- `go_interfaces.yaml` — inter-chain contacts; source files and md5 in its header
- `PEI1C_dimer_cg.pdb`, `PEI2C_dimer_cg.pdb` — residue centres of mass of the dimer models (bound start)
- `residues_CALVADOS3.csv` — copied from the CALVADOS examples

## Open points

- **ε is a placeholder.** Martini ε = 6 does not transfer. Calibrate against a
  dimer Kd or the Martini dimer stability (one dimer in a box, bound fraction → Kd).
- **Not yet run with the full CALVADOS package.** The Go force was checked with
  the patched module alone (pair energies on the real `go_interfaces.yaml`);
  `dry_run.py` and a short MD run are the next checks.
- **Structure and PAE come from different models** (dimer model coordinates and
  pLDDT, monomer PAE). The intra-chain confidence should be similar; check
  `restr_PEI1C.txt` / `restr_PEI2C.txt` after the first build.
- **Intra-chain contact sets differ** between the two models (CALVADOS 3 rule vs
  Snake Oil OV/rCSU list). Compare domain RMSD in a short run.
