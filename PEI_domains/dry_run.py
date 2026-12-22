"""Build a prepared system and print the energy of every force at the start.

No MD is run. Checks that the intra-chain Go restraints and the inter-chain
Go force are present and give sensible numbers. Bound-dimer runs are
evaluated at start.pdb, mixed boxes at the random start CALVADOS builds.

    python dry_run.py --path runs/PEI1C_dimer_eps0.9_r0
"""
import os
from argparse import ArgumentParser

import openmm
from openmm import app, unit
from yaml import safe_load

from calvados.sim import Sim

p = ArgumentParser()
p.add_argument('--path', required=True)
a = p.parse_args()

cfg = safe_load(open(os.path.join(a.path, 'config.yaml')))
comps = safe_load(open(os.path.join(a.path, 'components.yaml')))
mysim = Sim(a.path, cfg, comps)
mysim.build_system()

if cfg.get('restart') == 'pdb':
    pos = app.PDBFile(os.path.join(a.path, cfg['frestart'])).getPositions()
else:
    pos = mysim.pos * unit.nanometer

for i, f in enumerate(mysim.system.getForces()):
    f.setForceGroup(i)
context = openmm.Context(
    mysim.system,
    openmm.LangevinMiddleIntegrator(cfg['temp'] * unit.kelvin, 0.01 / unit.picosecond,
                                    0.01 * unit.picosecond),
    openmm.Platform.getPlatformByName('CPU'))
context.setPositions(pos)
print('\nenergy per force at the starting configuration:')
for i, f in enumerate(mysim.system.getForces()):
    e = context.getState(getEnergy=True, groups={i}).getPotentialEnergy()
    print(f'  {i:2d} {type(f).__name__:28s} {e.value_in_unit(unit.kilojoule_per_mole):12.2f} kJ/mol')
