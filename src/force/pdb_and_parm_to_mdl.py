"""
0100000101000100001000000011001000110000001100100011011000100000010010010100001101011000010000110010000001001110010010010100101101000001
TODO: allow for top intake
"""
from debugger import *
import MDAnalysis as md
import parmed as chem
def pdb_to_mdl(pdbfile:str,parmfile:str,out_name:str=None,multi:list=None,debug:bool=False):
  """
  function takes a .pdb file and a parm7 and outputs a .mdl for use
  in 1DRISM

  parameters
  ----------
  :param pdbfile: .pdb file containing 3D coordinates
  :param parmfile: .parm7 file containing pairwise potentials
  :param out_name: write out .mdl to this name
  :param multi: values for MULTI flag. multiplicity value for each site (i.e. water HOH, 1:O, 1:H_1 , 1:H_2) since it is symmetric we can use 1 O and 2 H
  :param debug: run verbose
  """
  #from pathlib import Path
  #import debugger
  ############## PARAMS
  debug_msg = "# [ PARM+PDB TO MDL ]:"
  to_debug = debugger(debug_msg,debug)
  if not out_name:
    #out_name = Path.stem(pdbfile)+".mdl"
    out_name = pdbfile[:-3]+"mdl"
    print(out_name)
  ##############
  stage = to_debug.db(f"READING PDB FILE {pdbfile}")
  tmp_u = md.Universe(pdbfile)
  if not multi:
    multi = [1 for _ in range(len(tmp_u.atoms))]
  ##############
  stage = to_debug.db(f"READING PARM7 FILE {parmfile}")
  t = chem.amber.AmberParm(parmfile)
  #t = chem.amber.amberformat.AmberFormat("cyanide.parm7")
  # need to add all of these
  t.add_flag(flag_name='COORD',flag_format="5e16.8",
            data=tmp_u.atoms.positions.flatten().tolist())#parm_data['COORD']
  t.add_flag(flag_name='MULTI',flag_format="10I8",
            data=multi)
  t.add_flag(flag_name='ATMTYP',flag_format="10I8",
            data=[i for i in range(len(tmp_u.atoms))])
  t.add_flag(flag_name='ATMNAME',flag_format="20a4",
            data=[name for name in tmp_u.atoms.names])
  #CHARGE needs a new name
  t.add_flag(flag_name='CHG',flag_format="5e16.8",
            data=[chg for chg in t.parm_data["CHARGE"]])
  t.add_flag(flag_name='LJEPSILON',flag_format="5e16.8",
            data=[eps for eps in t.LJ_depth])
  t.add_flag(flag_name='LJSIGMA',flag_format="5e16.8",
            data=[rad for rad in t.LJ_radius])
  t.write_parm(out_name)
  return
