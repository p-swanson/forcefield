## AD 03/18/2026 ICXC NIKA
import openmm as mm
from   openmm import app
# fix later
from openmm.app import *
from   openmm.unit import *
#import py3Dmol# as pymol
import MDAnalysis as md
import parmed as chem
from openff.toolkit.topology import Molecule, Topology
from openmmforcefields.generators import GAFFTemplateGenerator
import numpy as np
import MDAnalysis.transformations as mdt
import pdbfixer
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem import AllChem
import argparse
"""
This reads in a small molecule pdb file and
hypothetically returns a .parm7 and .rst7
.. why do I need two files ?? idk

I am using GAFF

So i need to input a PDB and a smiles string for connectivity..
I will also add hydrogens

TODO:
=======
read any format (.gro etc)
and write any format

get / make conformers
"""
####### ARGS
parser = argparse.ArgumentParser()
parser.add_argument("pdb",help="PDB file")
parser.add_argument("smile",help="SMILES string for PDB, use openBabel: https://www.cheminfo.org/Chemistry/Cheminformatics/FormatConverter/index.html")
args = parser.parse_args()
### PARAMS
recenter = False
PDB_ID = args.pdb[:-4]
buffer = 7
add_hyd = True
###

###
try:
    stage = "LOADING PDB"
    mol = Chem.MolFromPDBFile(args.pdb)
    tmp = "c1(ccc(cc1)S(=O)(=O)[O-])C" # charged
    # https://www.cheminfo.org/Chemistry/Cheminformatics/FormatConverter/index.html
    #reference_mol  = Chem.MolFromSmiles("Cc1ccc(S(=O)(=O)O)cc1")
    stage = "LOADING SMILES"
    reference_mol  = Chem.MolFromSmiles(args.smile)
    stage = "ASSIGNING BOND ORDER FROM SMILES"
    prepared_ligand = AllChem.AssignBondOrdersFromTemplate(reference_mol,mol)
    stage = "GETTING CONFORMER"
    prepared_ligand.AddConformer(mol.GetConformer(0))
    if add_hyd:
        stage = "ADDING HYDROGENS"
        prepared_ligand = Chem.rdmolops.AddHs(prepared_ligand, addCoords=True,addResidueInfo=True)
    stage = "PASSING TO MOLBLOCK"
    prepared_ligand = Chem.MolFromMolBlock(Chem.MolToMolBlock(prepared_ligand))
    stage = "CREATING FF"
    ff = ForceField(
        "amber/protein.ff14SB.xml",
        "amber/tip3p_standard.xml",
        "amber/tip3p_HFE_multivalent.xml",
    )
    stage = "READING MOLECULE"
    mol = Molecule.from_rdkit(prepared_ligand,allow_undefined_stereo=True) #Topology.from_pdb(args.pdb)
    topology = mol.to_topology()
    stage = "LOADING INTO GAFF"
    gaff = GAFFTemplateGenerator(molecules=mol)# ,allow_undefined_stereo=True)
    stage = "REGISTERING TEMPLATE GENERATOR"
    ff.registerTemplateGenerator(gaff.generator)
    stage = "REGISTERED TEMPLATE GENERATOR"
    stage = "CREATING SYSTEM"
    #fixer = Modeller(fixer.topology,fixer.positions)
    system = ff.createSystem(topology.to_openmm())
    stage = "PASSING TO PARMED"
    struct = chem.openmm.load_topology(topology.to_openmm(),system)
    stage = "WRITING TO PARM7"
    struct.positions = mol.conformers[0].to_openmm()
    struct.save(f'{PDB_ID}.parm7',overwrite=True)
    stage = "WRITING TO RST7"
    struct.save(f'{PDB_ID}.rst7',overwrite=True)
    if recenter:
        stage = "RECENTERING MOLECULE"
        ####################### Pass to MDAnalysis and recenter box
        temp = md.Universe(struct)#.select_atoms('all')
        coords = temp.atoms.positions
        """
        trans = [mdt.boxdimensions.set_dimensions([2*np.ceil(np.max(np.abs(coords[:,0]))+buffer),
                                  2*np.ceil(np.max(np.abs(coords[:,1]))+buffer),
                                  2*np.ceil(np.max(np.abs(coords[:,2]))+buffer),
                                  90,90,90]),
                                    mdt.center_in_box(temp.atoms,center='geometry')]
        """
        box_x = np.ceil(np.abs(np.max((coords[:,0]))-np.min((coords[:,0])))+buffer)
        box_y = np.ceil(np.abs(np.max((coords[:,1]))-np.min((coords[:,1])))+buffer)
        box_z = np.ceil(np.abs(np.max((coords[:,2]))-np.min((coords[:,2])))+buffer)
        temp.dimensions = [box_x,box_y,box_z,90,90,90]
        trans = mdt.center_in_box(temp.atoms,center='geometry')
        # we must multiply by 2 because all AF PDBS start at origin I_3*1
        temp.trajectory.add_transformations(trans)
        temp.atoms.write(f'fixed_{PDB_ID}.gro')
        temp.atoms.write(f'fixed_{PDB_ID}.pdb') 
except Exception as exc:
    print(exc)
    print("# [ MAKE TOP ]: FAILED AT STAGE:",stage)

#return 

