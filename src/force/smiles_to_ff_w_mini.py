# AD 4/6/26 ICXC NIKA
"""
generates a .top file (or openmm ff)
for a smiles string.
-----
adds hydrogens and energy minimizes structure 
with RDKit
"""
import os
import MDAnalysis as md
from openff.toolkit.topology import Molecule, Topology
import numpy as np
from MDAnalysis.transformations import center_in_box
#from episol import epipy
import parmed as chem
from rdkit import Chem
from rdkit.Chem import AllChem
from openff.toolkit.topology import Molecule
from openff.toolkit.utils import get_data_file_path
from openff.toolkit.typing.engines.smirnoff import ForceField
from openff.interchange import Interchange
import openmm
from openmm import unit
import argparse
#from episol import epipy
#######################################################
#                       PARAMS 
#######################################################
#####
parser = argparse.ArgumentParser()
parser.add_argument("smiles",type=str,help="smiles string")
parser.add_argument("buffer",type=float,help="min dist to unit cell")
args = parser.parse_args()
buffer = args.buffer
#######################################################
#                       PARAMS 
#######################################################
RANDOMSEED=0xf00d
mini = 1e-04
CONF = 10 # NUMBER OF CONFORMERS
#####
smiles_list = ["Cc1ccc2c(sc(-c3ccc(N(C)C)c(S(=O)(=O)O)c3)[n+]2C)c1S(=O)(=O)O"
,"O=C(Nc1nc(-c2cc(F)ccc2F)cs1)C1=NN(C2CCS(=O)(=O)C2)C(=O)CC1"
,"CC1CC(C)CC(NC(=O)NC(C(=O)O)C(C)C)C1"
,"O=C(C1CCOc2ccccc21)N1CCN(Cc2ccccc2)CC1"
,"O=C(CCCCOc1ccc2c(c1)CCCC2)NCCCO"
,"COC(OO)c1ccccc1C(O)O"
,"COc1ccc(OC)c(NC(=O)c2c(C)c(-c3ccc(Cl)cc3Cl)nc3ccccc23)c1"
,"COc1cc(C#N)c(OC)c(N)c1C"
,"C=CCOc1ccc(F)c(-c2nc(C(=O)Nc3cnccc3C3CC(C)C(O)C(N)C3)ccc2F)c1F"
,"CCOc1ccc(C(=O)NC(C(=O)N2CCOCC2)C(C)C)cc1"]
names = [chr(i+97).upper() for i in range(len(smiles_list))] # to char

#mols = [Chem.MolFromSmiles(x) for x in smiles_list[:2]]
#out_energies = []
# TODO: https://docs.datamol.io/stable/tutorials/Conformers.html
#######################################################
#                   END PARAMS 
#######################################################

for ind,name in enumerate(names):
  print("USING",name)
  mol = Chem.MolFromSmiles(smiles_list[ind])
  mol = Chem.rdmolops.AddHs(mol,addCoords=True)

  # geometry optimization step
  AllChem.EmbedMolecule(mol)
  AllChem.UFFOptimizeMolecule(mol)
  ##
  # use openFF..toolkit to accept rdkit object
  from_rdmol = Molecule.from_rdkit(mol,allow_undefined_stereo=True)
  topology = from_rdmol.to_topology()
  print("MAKING FF",)
  # we will use openFF to assign SMIRNOFF parameters
  sage = ForceField("openff_unconstrained-2.0.0.offxml") # WORKS 4/6/2026
  #OLD: GIVES BOND ERROR FOR HYDROGENS (CONSTRAINED) 
  # SEE https://github.com/openforcefield/openff-toolkit/issues/603
  #sage = ForceField("openff-2.0.0.offxml")

  interchange = Interchange.from_smirnoff(force_field=sage, topology=topology)
  # just pick the first conformer
  interchange.positions = from_rdmol.conformers[0]
  #openmm_system = interchange.to_gromacs('out')
  openmm_system = interchange.to_openmm()
  #os.remove("out.top")
  #interchange.to_top("out.top")
  #system = ff.createSystem(topology.to_openmm())
  if CONF:
      ############# GENERATE CONFORMERS ###################
      

      #####################################################
      stage = "CREATE SYSTEM"
      # TODO rdDistGeom.EmbedMultipleConfs(mol,10, randomSeed=RANDOMSEED)
      # https://docs.datamol.io/stable/tutorials/Conformers.html
      time_step = 2 * unit.femtoseconds  # simulation timestep
      temperature = 300 * unit.kelvin  # simulation temperature
      friction = 1 / unit.picosecond  # collision rate
      integrator = openmm.LangevinIntegrator(temperature, friction, time_step)
      simulation = interchange.to_openmm_simulation(integrator)
      print("SETTING VELOCITIES")
      simulation.context.setVelocitiesToTemperature(temperature)
      print("MINIMIZING ENERGY")
      simulation.minimizeEnergy(mini)
      out_position = simulation.context.getState(getPositions=True,enforcePeriodicBox=True).getPositions(asNumpy=True)
      #PDBFile.writeFile(pdb.topology, out_position, open(f"minimized_{outfile}.pdb", 'w'))
      stage = "PASSING TO PARMED"
      struct = chem.openmm.load_topology(topology.to_openmm(),openmm_system)
      #out_pos = np.array(out_position)
      #print(out_pos[:,:3])
      struct.positions = out_position #np.array(out_position)

  else:
    stage = "PASSING TO PARMED"
    struct = chem.openmm.load_topology(topology.to_openmm(),openmm_system)
    stage = "WRITING TO PARM7"
    ###################### TODO: GENERATE CONFORMERS: https://greglandrum.github.io/rdkit-blog/posts/2023-02-04-working-with-conformers.html
    conf = mol.GetConformer()
    struct.positions = conf.GetPositions() #mol.conformers[0].Ge#.to_openmm()
  #########################################################
  #                     WRITE OUT 
  #########################################################
  struct.save(f'fixed_{name}.parm7',overwrite=True)
  stage = "WRITING TO RST7"
  struct.save(f'fixed_{name}.rst7',overwrite=True)
  struct.save(f'EM_{name}.pdb',overwrite=True)
  ###########################################################
  tmp_u = md.Universe(f'EM_{name}.pdb')
  #OLD tmp_u = md.Universe(mol)
  # OLD coords = tmp_u.atoms.positions
  coords = tmp_u.atoms.positions
  #tmp_u.atoms.positions = out_position
  # Buffer will be greater than 1nm (our default cutoff)
  # here we set to 7A on each side, so at least 1.4 nm apart from the other side of
  # the molecule
  buffer = 5  # convert to A
  #

  box_x = np.ceil(np.abs(np.max((coords[:,0]))-np.min((coords[:,0])))+buffer)
  box_y = np.ceil(np.abs(np.max((coords[:,1]))-np.min((coords[:,1])))+buffer)
  box_z = np.ceil(np.abs(np.max((coords[:,2]))-np.min((coords[:,2])))+buffer)
  tmp_u.dimensions = [box_x,box_y,box_z,90,90,90]
  trans = center_in_box(tmp_u.atoms,center='geometry')

  tmp_u.trajectory.add_transformations(trans)
  tmp_u.atoms.write(f'fixed_{name}.pdb') # have to write out structure file
  """
  struct.save(f'{PDB_ID}.parm7',overwrite=True)
  stage = "WRITING TO RST7"
  struct.save(f'{PDB_ID}.rst7',overwrite=True)
"""
"""
## run 3DRISM
  test = epipy(f'fixed_mol.gro','out.top',gen_idc=True)
  test.ndiis = 15
  test.delvv = 0.5
  test.r_c = 0.9 # cutoff at 0.9 nm instead of 1 nm (default)
  test.err_tol = 1e-12
  test.rism(resolution=0.5)
  test.kernel(nt=2)
  # We will use epipy's automatic unit conversion
  # to specifiy our free energy units
  out_energies.append(test.free_energy('kcal/mol'))
  # get rid of our calculation files
  # we dont really care about saving them
  # this way we dont have files piling up
  try:
    os.remove("out.top")
    os.remove('fixed_mol_out.ts4s')
    os.remove('fixed_mol_out.log')
  except FileNotFoundError:
    continue
"""

