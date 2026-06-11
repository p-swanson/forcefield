from openmm.app import *
from openmm import *
from openmm.unit import *
from sys import stdout
import argparse
import numpy as np
############
parser = argparse.ArgumentParser()
#parser.add_argument("gro_file",type=str,help=".gro file")
parser.add_argument("pdb_file",type=str,help=".pdb file")
parser.add_argument("xml_file",type=str,help=".xml file from previous run")
args = parser.parse_args()
############
#gro = GromacsGroFile(args.gro_file)
pdb = PDBFile(args.pdb_file)
print("# READ FILES")
print("# USING",args.pdb_file,"AND",args.xml_file)
modeller = Modeller(pdb.topology,pdb.positions)
forcefield = ForceField('amber14-all.xml','amber14/tip3pfb.xml')
system = forcefield.createSystem(modeller.topology,nonbondedMethod=PME, nonbondedCutoff=1*nanometer,
        constraints=HBonds)
#top = GromacsTopFile('peo.top', periodicBoxVectors=gro.getPeriodicBoxVectors(),
#        includeDir='./')
#
"""
modeller.addHydrogens(forcefield)
print("# ADDED HYDROGENS")
modeller.addSolvent(forcefield,model="tip3p",boxSize = Vec3(250.,250.,250.)* angstrom)#,padding = 1*nanometer)
print("# ADDED SOLVENT")

system = forcefield.createSystem(modeller.topology,nonbondedMethod=PME, nonbondedCutoff=1*nanometer,
        constraints=HBonds)
print("# SYSTEM BUILT")
### MINIMIZE ON CPU
min_int = LangevinIntegrator(300*kelvin,1/picosecond,1*femtoseconds)
min_plat = Platform.getPlatformByName('CPU')
mini_sim = Simulation(modeller.topology,system,min_int,min_plat)
mini_sim.context.setPositions(modeller.positions)
print("# MINIMIZING ENERGY ON CPU...")
mini_sim.minimizeEnergy(tolerance=0.1)
print("# ENERGY MINIMIZED")
#minimized_positions = mini_sim.context.getState(getPositions=True).getPositions()
mini_sim.context.setVelocitiesToTemperature(300*kelvin)
print("# PERFORMING SHORT EQ-SIM ON CPU")
# Reporters
mini_sim.reporters = []
mini_sim.reporters.append(XTCReporter(f'{args.pdb_file[:-4]}_em.xtc', 100))
mini_sim.reporters.append(StateDataReporter(f"{args.pdb_file[:-4]}_em.csv",100,
                                              time=True,
                                              density=True,
                                              potentialEnergy=True,
                                              totalEnergy=True,
                                              temperature=True,
                                              volume=True))

mini_sim.step(1000)
positions = mini_sim.context.getState(getPositions=True).getPositions()
app.PDBFile.writeFile(mini_sim.topology, positions,open(f'{args.pdb_file[:-4]}_em.pdb', 'w'))
mini_sim.saveState(f'{args.pdb_file[:-4]}_em.xml') # save output config for equilbration run
print("# EQ ON CPU FINISHED")

platform = Platform.getPlatformByName('CPU')
#platform = Platform.getPlatformByName('CUDA')

integrator = LangevinMiddleIntegrator(300*kelvin, 1/picosecond, 0.004*picoseconds)
system.addForce(MonteCarloBarostat(1*bar, 300*kelvin))
#simulation.context.reinitialize(preserveState=True)

simulation = Simulation(modeller.topology, system, integrator,platform)
simulation.context.setPositions(modeller.positions)
simulation.context.setVelocitiesToTemperature(300*kelvin,123456)
simulation.minimizeEnergy(tolerance=1e-04)
min_position = simulation.context.getState(getPositions=True).getPositions()
mini_sim.saveState('em.xml') # save output config for equilbration run
##
"""
platform = Platform.getPlatformByName('CUDA')
#prop = {'CudaDeviceIndex': '0,1', 'CudaPrecision': 'mixed'}

integrator = LangevinMiddleIntegrator(300*kelvin, 1/picosecond, 0.002*picoseconds)
system.addForce(MonteCarloBarostat(1*bar, 300*kelvin))
#simulation.context.reinitialize(preserveState=True)

simulation = Simulation(modeller.topology, system, integrator,platform)#,prop)
simulation.context.setPositions(modeller.positions)
simulation.context.setVelocitiesToTemperature(300*kelvin,123456)
# LOAD CPU-EM
simulation.loadState(args.xml_file)
print("# LOADED EM STATE, STARTING PRODUCTION RUN")
#simulation.reporters.append(XTCReporter(f'{args.pdb_file[:-4]}.xtc', 1000))
simulation.reporters.append(XTCReporter(f'cont_{args.pdb_file[:-4]}.xtc', 50000))
simulation.reporters.append(StateDataReporter(f'cont_{args.pdb_file[:-4]}.csv', 500000, step=True,
                                              potentialEnergy=True, temperature=True,volume=True))
simulation.step(30000000)
print("# SIMULATION FINISHED")
#PDBFile.writeFile(simulation.topology, out_position, open(f'final_frame_{args.pdb_file}.pdb', 'w'))
#PDBFile.writeFile(simulation.topology, out_position, open(f'final_frame_{args.pdb_file}.pdb', 'w'))
out_position = simulation.context.getState(getPositions=True).getPositions()
#PDBFile.writeFile(simulation.topology, out_position, open(f'final_frame_{args.pdb_file}.pdb', 'w'))

PDBFile.writeFile(simulation.topology, out_position, open(f'cont_{args.pdb_file[:-4]}.pdb', 'w'))
