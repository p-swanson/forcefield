import openmm as mm
from   openmm import app
from   openmm.unit import *
#import MDAnalysis as md
import parmed
#import py3Dmol
#import mdtraj as md
import numpy as np
import pandas as pd
############################
# Simulation parameters at neutral pH using HPS parameters from CALVADOS 2 FF
#https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10450847/
name = 'iso_runs_test'
temperature = 293.15*kelvin #RT
pressure = 1*bar
mass = 128.12*amu # HPS mass for Q
sig = 6.020*angstrom #sigma
r_c =2.4*nanometer # LJ cutoff using Bayesian optimized stickiness parameter from https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10450847/
eps = 0.8368*kilojoule/mole #
l = 0.3934318551056041*dimensionless # lambda HPS scale
K = 8368*kilojoule/mole/nanometer**2# kJ/mol/nm^2 std LJ: 100

bond_length = 0.38*nanometer
box_size = 150*angstrom # ~ 300mg/mL from https://doi.org/10.1021/acs.jpcb.0c10489
# in the future I will properly initiate the density based on slab equilibration but for now this will do
#box_size = 48*angstrom#75*angstrom
#cutoff   = 3 * sig = r_c
chain_len = 20
n_chains = 225
natom    = chain_len*n_chains
#### iso config parameters
n_iso_run = 3
box_vecs = box_size*np.eye(3)
################################ build system
from parmed import Structure, Atom, Bond, Angle, Dihedral

s  = Structure()
# 25 chains, one for each letter of the alphabet except Z so we have 5x5 grid
#chain_name = [f'{chr(i)}{j}' for j in range(5) for i in range(ord('A'),ord('Y')+1)]
chain_name = [f'{chr(i)}{j}' for j in range(9) for i in range(ord('A'),ord('Y')+1)]
resid_count = int()
total_count = int()
for n in chain_name:
  #resid_count = total_count
  for i in range(chain_len):
    s.add_atom(atom     =  Atom(name='Q',  mass=mass),
              resname  = "LJ",
              resnum   =  resid_count,
              chain    = f'{n}')
    resid_count += 1
  #total_count += resid_count

s.positions = [(x, y, z) for x in range(int(n_chains**0.5)) for y in range(int(n_chains**0.5)) for z in range(chain_len)]

#for i in range(natom-1):
#  s.bonds.append(Bond(s.atoms[i], s.atoms[i+1]))
bond_count = int()
#total_bond = int()
for e in range(n_chains):
  #bond_count = total_bond
  for i in range(chain_len-1):
    s.bonds.append(Bond(s.atoms[i], s.atoms[i+1]))
    bond_count += 1
  #total_bond += bond_count
  bond_count += 1

s.save(f'{name}.pdb', overwrite=True)
s.save(f'{name}.psf', overwrite=True)
s.topology.setPeriodicBoxVectors(box_vecs)
########################################## add particles to the system
system = mm.System()

for i in range(natom):
  system.addParticle(s.atoms[i].mass)

system.setDefaultPeriodicBoxVectors(*box_vecs )
################################################
# epsilon = 0.8368 for all particles just save time by ading as a global parameter
energy_expression = 'eps*select(step(r-2^(1/6)*sig),4*l*((sig/r)^12-(sig/r)^6-shift),4*((sig/r)^12-(sig/r)^6-l*shift)+(1-l))'
force = mm.CustomNonbondedForce(energy_expression+';eps=sqrt(eps1*eps2); sig=0.5*(sig1+sig2); l=0.5*(l1+l2); shift=(0.5*(sig1+sig2)/2.0)^12-(0.5*(sig1+sig2)/2.0)^6')

force.addPerParticleParameter('eps')
force.addPerParticleParameter('sig')
force.addPerParticleParameter('l')
# Particles are assigned properties in the same order as they appear in the System object
for _ in range(natom):
    force.addParticle([eps,sig,l])

# Set force cutoff parameters
force.setNonbondedMethod(mm.NonbondedForce.CutoffPeriodic)
force.setCutoffDistance(r_c)       # set cutoff  distance at 2.4 nm formerly according to bayesian optimized parameter

# Add exclusions between bonded residues

force.createExclusionsFromBonds([(i+e*chain_len,i+e*chain_len+1) for e in range(n_chains) for i in range(chain_len-1) ], 1) # exlcude bonded particles from LJ

### Create Harmonic force
force2 = mm.HarmonicBondForce()
### Add bonds
bond_count = int()
total_bond = int()
for o in range(n_chains):
  #bond_count = total_bond
  for _ in range(chain_len-1):
    force2.addBond(bond_count, bond_count+1, bond_length,K) # std LJ: 1.5*sig
    bond_count += 1
  #total_bond += bond_count
  bond_count += 1

### Add a force to remove Center of Mass motion to prevent drifting of molecule for trial runs
#force3 = mm.CMMotionRemover()

# Added forces to system
system.addForce(force)
system.addForce(force2)
#system.addForce(force3)

########################################## minimize and equilibrate with CPU
"""
min_int = mm.LangevinIntegrator(temperature,1/picosecond,2*femtoseconds)
min_plat = mm.Platform.getPlatformByName('CPU')
pdb = app.PDBFile('mini_lb_to_sm_test_prod.pdb')
#pdb.topology.setPeriodicBoxVectors(box_vecs)
mini_sim = app.Simulation(pdb.topology,system,min_int,min_plat)
mini_sim.context.setPositions(s.positions)
#mini_sim.loadState('lb_prod_output2.xml')
mini_sim.minimizeEnergy()
#minimized_positions = mini_sim.context.getState(getPositions=True).getPositions()
mini_sim.context.setVelocitiesToTemperature(temperature)

# Reporters
mini_sim.reporters = []
mini_sim.reporters.append(app.DCDReporter(f'{name}_em.dcd', 500000))
mini_sim.reporters.append(app.StateDataReporter(f"{name}_em.csv", 500000,
                                              time=True,
                                              density=True,
                                              potentialEnergy=True,
                                              totalEnergy=True,
                                              temperature=True,
                                              volume=True))

mini_sim.step(500000)
positions = mini_sim.context.getState(getPositions=True).getPositions()
app.PDBFile.writeFile(mini_sim.topology, positions, open(f'{name}_em.pdb', 'w'))
mini_sim.saveState(f'{name}_em.xml') # save output config for equilbration run

"""

##################################### production with GPU
"""                         
integrator = mm.CompoundIntegrator()
integrator.addIntegrator(mm.LangevinIntegrator(temperature, 1/picosecond, 2*femtoseconds))
integrator.addIntegrator(mm.VerletIntegrator(0.1*femtoseconds)) #
"""

integrator = mm.LangevinIntegrator(temperature,1/picosecond,2*femtoseconds)

platform = mm.Platform.getPlatformByName('CUDA')
prop = {'CudaDeviceIndex': '0,1,2,3', 'CudaPrecision': 'single'}
simulation = app.Simulation(s.topology,
                            system,
                            integrator,platform,prop)
"""
#simulation.context.setPositions(positions)
#simulation.minimizeEnergy()# minimize again just in case values too large for gpu
#integrator.setCurrentIntegrator(0)
# - Initialize velocities with random values at RT.
#simulation.loadState(f'{name}_em.xml')
simulation.loadState('mini_lb_to_sm_test_prod_cont_output.xml')
simulation.context.setVelocitiesToTemperature(temperature)

# Reporters
simulation.reporters = []
simulation.reporters.append(app.DCDReporter(f'{name}_traj.dcd', 50000,enforcePeriodicBox=True))
#simulation.reporters.append(app.PDBReporter('ljtraj.pdb', 100),enforcePeriodicBox=True))
simulation.reporters.append(app.StateDataReporter(f"{name}_scalars.csv", 50000,
                                              time=True,
                                              density=True,
                                              potentialEnergy=True,
                                              totalEnergy=True,
                                              temperature=True,
                                              volume=True))

simulation.step(5000000)
positions = simulation.context.getState(getPositions=True).getPositions()
app.PDBFile.writeFile(simulation.topology, positions, open(f'{name}_output.pdb', 'w'))
simulation.saveState(f'{name}_output.xml') # save output config for iso-config ensemble
 mini_lb_to_sm_test_cont_prod_output.xml"""
# run iso config trajectories will modify ensemble in future for now just keep it at NVT
#simulation.loadState(f'{name}_output.xml') # save output config for iso-config ensemble
simulation.loadState('mini_lb_to_sm_test_cont_prod_output.xml')
n_iso_run = 10
print("state loaded")
for run in range(n_iso_run): # no energy minimization
  simulation.context.setVelocitiesToTemperature(temperature) # sets acoording to boltzman
  #simulation.reporters.append(app.PDBReporter(f'iso_{run}.pdb', 100))
  simulation.reporters.append(app.DCDReporter(f'iso_{run}.dcd', 50000,enforcePeriodicBox=True))
  simulation.reporters.append(app.StateDataReporter(f"iso_{run}_scalars.csv", 50000,
                                              time=True,
                                              density=True,
                                              potentialEnergy=True,
                                              totalEnergy=True,
                                              temperature=True,
                                              volume=True))
  simulation.step(5000000)
  print(f'run {run} finished ...')
