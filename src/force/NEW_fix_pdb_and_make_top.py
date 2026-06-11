## AD 11/17/2025 ICXC NIKA
"""
upload a pdb file and 
add missing residues and atoms..
also return a .top file and .gro and .pdb
centered, with a new box
"""
# TODO: dont need all of these packages
import openmm as mm
from   openmm import app
# fix later
from openmm.app import *
from   openmm.unit import *
#import py3Dmol# as pymol
import MDAnalysis as md
import parmed as chem
#from openff.toolkit.topology import Molecule, Topology
import numpy as np
import MDAnalysis.transformations as mdt
import pdbfixer
import argparse
####### params
debug_msg = "# [ PDB TO TOP ]:"
####### ARGS
parser = argparse.ArgumentParser()
parser.add_argument("pdb",help="PDB file")
args = parser.parse_args()
############################################################# TODO: this sucks, optimize input params
PDB_ID = args.pdb[:-4]  # TODO: why did i do this?
buffer = 7              # write out .gro and .pdb with this minimum image (A) to PBC side x,y,z
include_ions = False    #
FF = 'charmm'           # ff to use: 'amber','charmm'
print(debug_msg,"USING FF:",FF)
############################################################# TODO: this sucks, optimize input params
if FF.lower() =='charm':
    FF = ['charmm36_2024.xml','charmm36_2024/spce.xml']
else:
    FF = ['amber14-all.xml','amber14/tip3pfb.xml']
# SEE ligand version to automatically generate with GAFF 
# including ligands will probably break the topology generation
# as there are a lot of goofy ligands in the PDB
# if you want to include ligands see our ligand/small molecule
# tutorial
#############################################################
if include_ions:
  ion_string = "not (element C or element H or element N or element O or element P or element S or element Fe)"
  ions = md.Universe(f'{PDB_ID}.pdb').select_atoms(f'(not protein) and {ion_string}')
  if len(ions) > 0:
          ions.atoms.write('ions.pdb')
          ion = pdbfixer.PDBFixer('ions.pdb')
  else:
    include_ions = False
    print(f'PDB {PDB_ID} does not have any ions')

fixer = pdbfixer.PDBFixer(f'{PDB_ID}.pdb')
#forcefield = app.ForceField('amber14-all.xml','amber14/tip3pfb.xml')#charmm36.xml')
forcefield = app.ForceField(FF[0],FF[-1])

stage = "Finding missing residues..."
fixer.findMissingResidues()

stage = "Finding nonstandard residues..."

chains = list(fixer.topology.chains())
keys = fixer.missingResidues.keys()
keys = [i for i in fixer.missingResidues.keys()]
for key in keys:
    chain = chains[key[0]]
    if key[1] == 0 or key[1] == len(list(chain.residues())):
        del fixer.missingResidues[key]

fixer.findNonstandardResidues()

#fixer.findNonstandardResidues()
stage = "Replacing nonstandard residues..."
fixer.replaceNonstandardResidues()
stage = "Removing heterogens..."


#fixer.removeHeterogens(keepWater=False)
stage = "Finding missing atoms..."
fixer.findMissingAtoms()
stage = "Adding missing atoms..."
fixer.addMissingAtoms()

stage = "Adding missing hydrogens..."
fixer.addMissingHydrogens(pH=7)
#stage = "Writing PDB file..."
#app.PDBFile.writeFile(fixer.topology, fixer.positions, 'fixed_1ALU.pdb')
stage = "Create System..."

fixer = Modeller(fixer.topology,fixer.positions)

if include_ions:
        fixer.add(ion.topology,ion.positions)

system = forcefield.createSystem(fixer.topology)

#fixer = Modeller(small.topology,small.positions)

struct = chem.openmm.load_topology(fixer.topology,system)

struct.positions = fixer.positions
struct.save(f'{PDB_ID}.top',overwrite=True)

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

