"""
AD 4.9.2026 ICXC NIKA

read in Amber 1drism .inp file
"""
from debugger import *

class amber_inp(dict):
  def __init__(self,filename:str=None,outname:str=None,debug:bool=False):
    # should import some stuff about os but idc
    debug_msg = "# [ AMBER INP ]:"
    self.debugger = debugger(debug_msg,debug)
    pass

    #def read_inp(cls,filename:str,outname:str=None):
    """
    read an .inp file for 1DRISM calculation
    """
    # TODO: if no filename, create empty dict
    self.filename = filename
    if not outname:
      outname = filename
    self.outname = outname
    # open file and read, looking for pointers SPECIES and PARAMETERS
    # i made this in a hurry so dont judge me okay?
    linecount = int()
    stage = self.debugger.db(f"OPENING FILE {filename}")
    with open(filename,"r") as r:
      for line in r:
        linecount += 1
        try:
          if line.startswith("!") or line.startswith("/") :
            continue

          if line.startswith("&"):
            # test SPECIES and PARAMETERS
            #cls["SPECIES"]
            t_key = line[1:].strip()
            # if species, add new name so we dont overwrite

            stage = self.debugger.db(f"FOUND {line[1:].strip()}")
            if t_key == "SPECIES":
              self[line[1:].strip()] = {"TMP_MDL":{}} # for multiple species
            else:
              self[line[1:].strip()] = {}
          ###########################################
          #                 READ IN DATA
          ###########################################
          else:
            t_data = line.split(",")
            if t_key=="PARAMETERS":
              for items in t_data:
                t_items = items.split()
                spec_key = t_items[0]
                spec_val = t_items[-1]
                stage = self.debugger.db(f"USING KEY:{spec_key}; VALUE: {spec_val}")
                self[t_key][spec_key] = spec_val
          ###########################################

            if t_key=="SPECIES":
              tmp_data = []
              # need to find model name first
              for items in t_data:
                t_items = items.split()
                spec_key = t_items[0]
                spec_val = t_items[-1]
                stage = self.debugger.db(f"USING KEY:{spec_key}; VALUE: {spec_val}")
                ######### if we hit the model (i.e. end)
                self[t_key]["TMP_MDL"][spec_key] = spec_val
                if spec_key=="MODEL":
                  mdl = spec_key
                  mdl_name = spec_val
                  #TODO: fix
                  self[t_key][mdl_name] = self[t_key].pop("TMP_MDL")
                  for [spec_key,spec_val] in tmp_data:
                    self[t_key][mdl_name][spec_key] = spec_val
                else:
                  tmp_data.append([spec_key,spec_val])
        except IndexError:
          continue
    return

  def write(cls,outname:str=None):
    """
    write out to new mdl
    """
    # TODO: if os.system exists, rename
    if not outname:
      cls.outname = cls.filename
    else:
      cls.outname = outname
    linecount = int()
    stage = cls.debugger.db(f"WRITING TO {cls.outname}; WARNING THIS WILL OVERWRITE")
    with open(cls.outname,"w+") as r:
      try:
        r.write("&PARAMETERS\n")
        for (key,val) in cls['PARAMETERS'].items():
          stage = cls.debugger.db(f"WRITING PARAMETERS; KEY:{key}; VALUE: {val}")
          if key=="NSP":
            val = len(cls['SPECIES'])
          r.write(f"{key}={val},")

        r.write("\n/")
        for (name,val) in cls['SPECIES'].items():
          r.write("\n&SPECIES\n")
          for (key,val) in cls['SPECIES'][name].items():
            stage = cls.debugger.db(f"WRITING SPECIES; KEY:{key}; VALUE: {val}")
            r.write(f"{key}={val},")
          r.write("\n/")
        #r.write("\n/\n")
        r.write("\n")
      except Exception as exc:
        print(f"FAILED AT STAGE:{stage} ON LINE:{linecount}",exc)

    return
  def species(cls):
    return cls["SPECIES"]

  def params(cls):
    return cls["PARAMETERS"]

  def add_mdl(cls,mdlname):
    """
    need to update NSP if new species is added
    """
    cls["SPECIES"][mdlname] = {'units': "'g/cm^3'", 'DENSITY': '1.7D0', 'MODEL': f'"{mdlname}"'}
    #for (key,val) in cls["SPECIES"].items():
    return


