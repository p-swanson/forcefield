"""
49 43 58 43 20 4E 49 4B 41
-------------------------------------------------
Series of functions for all-atom simulations
using openmm.

Copywrite: ME, unless specified. 
-------------------------------------------------
**************** GPL-3.0 License.****************
"""
def make_pep(seq:str,outname:str=None,debug=False):
  """
  AD 4/3/2026
  make a pdb file containing an user specified sequence
  the structure of the resulting protein will be linear and flat
  :param seq: sequence of single letter amino acids
  :param outname: output file name, deafult to AA seq
  """
  # from pymol imort cmd
  # from utils import debugger
  #################
  debug_msg = "# [ PEPTIDE BUILDER ]:"
  dbg = debugger(debug_msg,debug)
  #################
  seq = seq.upper()
  if not outname:
    if len(seq) < 15:
      outname = seq+".pdb"
    else:
      stage =dbg.db("SEQUENCE TOO LONG, SETTING NAME TO long_sequence")
      outname = "long_sequence.pdb"
  stage = dbg.db(f"READ SEQUENCE {seq}")
  cmd.delete("all") # delete existing pymol instances
  # HYDROGENS FAIL
  cmd.fab(seq,name="test",chain='A',hydro=0,ss=4)
  stage = dbg.db("BUILT SEQUENCE")
  cmd.save(outname,"test")
  stage = dbg.db(f"WROTE TO {outname}")
  cmd.delete("all")
  return
  def fix_pdb(pdb:str,outname:str=None,pH:float=7.4,add_solv:bool=True,mini:float=1e-04,
            make_box:list=None,write_top:str=None,debug:bool=False):
  """
  AD 4/2/26 ICXC NIKA
  -------------------
  reads in a pdb file and adds missing atoms and residues.
  will also add box and stuff..

  :param pdb: path/to/file/name.pdb
  :param outname: path/to/outputfile/name.pdb, fixed.pdb if None
  :param pH: pH to add hydrogens, default 7.4
  :param add_solv: add solvent, will add ions to neutralize any charge
  :param mini: energy minimize to this tolerance, if None, then dont min at all
  :param write_top: write .top file
  :param make_box: make periodic cell with this buffer distance to nearest edge (A)
  """
  import MDAnalysis.transformations as mdt
  import parmed as chem
  from  pdbfixer import PDBFixer
  ###################################
  debug_msg = "# [ FIX PDB ]:"
  tdb = debugger(debug_msg,tp=debug)
  buffer = make_box
  if not outname:
    outname = "fixed_out.pdb"
  if add_solv:
    forcefield = ForceField('amber14-all.xml','amber14/tip3pfb.xml')#charmm36.xml')
  else:
    forcefield = ForceField('amber14-all.xml', 'implicit/gbn2.xml')
  ###################################
  """ OLD: WORKS
  fixer = PDBFixer(filename=pdb)

  fixer.addMissingHydrogens(pH)

  fixer.findMissingResidues()

  fixer.findMissingAtoms()
  fixer.addMissingAtoms()

  PDBFile.writeFile(fixer.topology, fixer.positions, open('fixed.pdb', 'w'))
  """
  ###################################
  try:
    fixer = PDBFixer(filename=pdb)
    tdb.db(f"TOTAL ATOMS: {len(fixer.positions)}")
    #forcefield = ForceField('amber14-all.xml','amber14/tip3pfb.xml')#charmm36.xml')
    stage = tdb.db("Finding missing residues...")
    fixer.findMissingResidues()
    stage = tdb.db("Finding nonstandard residues...")
    fixer.findNonstandardResidues()
    #fixer.findNonstandardResidues()
    stage = tdb.db("Replacing nonstandard residues...")
    fixer.replaceNonstandardResidues()
    tdb.db(f"TOTAL ATOMS: {len(fixer.positions)}")

    stage = tdb.db("Removing heterogens...")
    fixer.removeHeterogens()#keepWater=False)
    stage = tdb.db("Finding missing atoms...")
    fixer.findMissingAtoms()
    stage = tdb.db("Adding missing atoms...")
    fixer.addMissingAtoms()
    tdb.db(f"TOTAL ATOMS: {len(fixer.positions)}")

    stage = tdb.db("Adding missing hydrogens...")
    fixer.addMissingHydrogens(pH)
    tdb.db(f"TOTAL ATOMS: {len(fixer.positions)}")

    #stage = "Writing PDB file..."
    #app.PDBFile.writeFile(fixer.topology, fixer.positions, 'fixed_1ALU.pdb')
    #stage = debug_msg+"passing to modeller"
    #fixer = Modeller(fixer.topology,fixer.positions)
    ## add solvent

    if add_solv:
      stupid_flag = False
      #if not make_box:
        # TODO: THIS DOESNT RECENTER AND GIVES AN ERROR LATER ON
      maxSize = buffer*angstrom+max(max((pos[i] for pos in fixer.positions))-min((pos[i] for pos in fixer.positions)) for i in range(3))
      boxSize = maxSize*Vec3(1, 1, 1)
      fixer.addSolvent(boxSize)
      #else:
      #  fixer.addSolvent(boxSize=make_box)

    #else:
    stage = tdb.db("pass to mdanalysis")
    # okay this is bad..
    # TODO: fix
    #temp = md.Universe(fixer.topology) # RANDOMLY BREAKES
    #print("FART",temp.atoms.positions)
    #
    PDBFile.writeFile(fixer.topology,fixer.positions,open(f'tmp.pdb', 'w'))
    stage = tdb.db("centering")
    temp = md.Universe('tmp.pdb')#.select_atoms('all')
    coords = temp.atoms.positions
    #print(len(coords))
    # if need be coords = fixer.getPositions()
    box_x = np.ceil(np.abs(np.max((coords[:,0]))-np.min((coords[:,0])))+buffer)
    box_y = np.ceil(np.abs(np.max((coords[:,1]))-np.min((coords[:,1])))+buffer)
    box_z = np.ceil(np.abs(np.max((coords[:,2]))-np.min((coords[:,2])))+buffer)
    # TODO: fix
    #temp = md.Universe(fixer.topology)
    max_t = np.max([box_x,box_y,box_z])
    temp.dimensions = [max_t,max_t,max_t,90,90,90]

    trans = mdt.center_in_box(temp.atoms,center='geometry')
    # we must multiply by 2 because all AF PDBS start at origin I_3*1
    temp.trajectory.add_transformations(trans)
    temp.atoms.write(f'fixed_out.pdb')
    #TODO: FIX
    fixer = PDBFixer('fixed_out.pdb') # load up Mr. PDB
    #stage = tdb.db("adding solvent")
    #fixer.addSolvent(Vec3(max_t,max_t,max_t)*angstrom)
      ####################################

    stage = tdb.db("creating system...")
    system = forcefield.createSystem(fixer.topology)

    #fixer = Modeller(small.topology,small.positions)
    if write_top:
      #TODO: TEST
      stage = tdb.db("passing to ParmEd")
      struct = chem.openmm.load_topology(fixer.topology,system)
      struct.positions = fixer.positions
      stage = tdb.db(f"writing .top file to {write_top}")
      struct.save(write_top,overwrite=True)

    if mini:
      RT = 293.15
      stage = tdb.db("getting platform")
      platform = Platform.getPlatformByName('CPU')
      stage = tdb.db("setting integrator")
      integrator = LangevinMiddleIntegrator(RT*kelvin, 1/picosecond, 0.002*picoseconds)
      stage = tdb.db("init simulation")
      simulation = Simulation(fixer.topology, system, integrator,platform)
      stage = tdb.db("setting positions")
      simulation.context.setPositions(fixer.positions)
      stage = tdb.db("Minimizing energy (Monte Carlo)")
      simulation.minimizeEnergy(tolerance=mini) # minimize so it doesnt explode
      stage = tdb.db("Writing out...")
      out_position = simulation.context.getState(getPositions=True,enforcePeriodicBox=True).getPositions()
      PDBFile.writeFile(fixer.topology,out_position,open(outname, 'w'))

  except Exception as exc:
    print(exc,f"\n{debug_msg} FAILED AT STAGE: \n{stage}")

  return
