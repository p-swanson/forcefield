# AD 3/13/26 ICXC NIKA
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
from episol import epipy
from rdkit import Chem
from rdkit.Chem import AllChem
from openff.toolkit.topology import Molecule
from openff.toolkit.utils import get_data_file_path
from openff.toolkit.typing.engines.smirnoff import ForceField
from openff.interchange import Interchange
#####
#mols = [Chem.MolFromSmiles(x) for x in smiles_list[:5]]
out_energies = []
for name in smiles_and_names.keys():
  mol = Chem.MolFromSmiles(smiles_and_names[name])
  mol = Chem.rdmolops.AddHs(mol,addCoords=True)

  # geometry optimization step
  AllChem.EmbedMolecule(mol)
  AllChem.UFFOptimizeMolecule(mol)
  ##
  # use openFF..toolkit to accept rdkit object
  from_rdmol = Molecule.from_rdkit(mol,allow_undefined_stereo=True)
  topology = from_rdmol.to_topology()
  # we will use openFF to assign SMIRNOFF parameters
  sage = ForceField("openff-2.0.0.offxml")
  interchange = Interchange.from_smirnoff(force_field=sage, topology=topology)
  # just pick the first conformer
  interchange.positions = from_rdmol.conformers[0]
  #openmm_system = interchange.to_gromacs('out')
  openmm_system = interchange.to_openmm()
  #os.remove("out.top")
  interchange.to_top("out.top")
  tmp_u = md.Universe(mol)
  coords = tmp_u.atoms.positions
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
  tmp_u.atoms.write(f'fixed_mol.gro') # have to write out structure file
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

