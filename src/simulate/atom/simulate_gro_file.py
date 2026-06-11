from openmm.app import *
from openmm import *
from openmm.unit import *
from sys import stdout
import argparse
############
parser = argparse.ArgumentParser()
#parser.add_argument("gro_file",type=str,help=".gro file")
parser.add_argument("pdb_file",type=str,help=".pdb file")
#paser.add_argument("top_file",type=str,help=".top topology for the .gro file")
args = parser.parse_args()
############
#gro = GromacsGroFile(args.gro_file)
pdb = PDBFile(agrs.pdb_file)
print("read pdb")
modeller = Modeller(pdb.topology,pdb.positions)
forcefield = ForceField('amber19-all.xml', 'amber19/tip3pfb.xml')
#top = GromacsTopFile('peo.top', periodicBoxVectors=gro.getPeriodicBoxVectors(),
#        includeDir='./')
#
modeller.addHydrogens(forcefield)
modeller.addSolvent(forcefield,model="tip3p",padding = 1*nanometer)

system = top.createSystem(nonbondedMethod=PME, nonbondedCutoff=1*nanometer,
        constraints=HBonds)
platform = Platform.getPlatformByName('CPU')

integrator = LangevinMiddleIntegrator(300*kelvin, 1/picosecond, 0.004*picoseconds)
system.addForce(MonteCarloBarostat(1*bar, 300*kelvin))
simulation.context.reinitialize(preserveState=True)

simulation = Simulation(top.topology, system, integrator,platform)
simulation.context.setPositions(pdb.positions)
simulation.context.setVelocitiesToTemperature(300*kelvin,123456)
simulation.minimizeEnergy(tolerance=1e-04)
##
simulation.reporters.append(XTCReporter(f'{args.pdb_file[:-4]}.xtc', 1000))
simulation.reporters.append(StateDataReporter(f'{args.pdb_file[:-4]}.csv', 1000, step=True,
                                              potentialEnergy=True, temperature=True,volume=True))
simulation.step(10000)
print("Simulation finished")
out_position = simulation.context.getState(getPositions=True).getPositions()
PDBFile.writeFile(top.topology, out_position, open(f'final_frame_{args.pdb_file}.pdb', 'w'))
