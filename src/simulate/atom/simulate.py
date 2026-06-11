"""
49 43 58 43 20 4E 49 4B 41
-------------------------------------------------
these files are for setting up and running 
simulations. Uh, yeah thats about it
-------------------------------------------------
**************** GPL-3.0 License.****************
"""
from ...file_utils import debugger


def simulate_EQ(pdbfile:str,ff:str='implicit',outfile:str=None,mini:float=1e-04,
                plataeu_check:int=None,err_tol:float=100,max_steps:int=10000,debug:bool=True):
  """
  AD 4/2/26 ICXC NIKA
  -------------------
  reads in a pdb file and adds missing atoms and residues.
  will also add box and stuff..

  :param pdbfile: path/to/file/name.pdb
  :param outfile: path/to/outputfile/name.pdb and .xtc files, EQ.pdb if None
  :param ff: solvent forcefield to use, 'implicit' for gb2 'explicit' for tip3p
  :param mini: energy minimize to this tolerance, if None, then dont min at all
  :param plataeu_check: step to check whether energy has plateaued and to stop sim
  :param max_steps: maximum nuber of steps to run EQ
  :param err_tol: min difference between plateu_checks
  """
  debug_msg = "# [ SIM EQ ]:"
  tdb = debugger(debug_msg,tp=debug)
  ##################################
  TEMP = 293.15*kelvin
  PRES = 1*bar
  err_tol = err_tol * kilojoules_per_mole
  ##################################
  if not outfile:
    outfile = "EQ"
  if not plataeu_check:
    n_steps = max_steps
    err_tol = 9999
  else:
    n_steps = plataeu_check
  try:
    stage = tdb.db("READ PDB")
    pdb = PDBFile(pdbfile) # load up Mr. PDB
    stage = tdb.db(f"USING PDB: {pdbfile}, BOX VECS:{pdb.topology.getPeriodicBoxVectors()}")
    stage = tdb.db("GET PLATFORM")
    platform = Platform.getPlatformByName('CPU')
    if ff == 'implicit':
      forcefield = ForceField('amber14-all.xml', 'implicit/gbn2.xml') # use implicit solvent to speed things up
    else:
      forcefield = ForceField('amber14-all.xml','amber14/tip3pfb.xml')
    # this is a bad idea bc we wont have any salt...
    stage = tdb.db("CREATING SYSTEM")
    system = forcefield.createSystem(pdb.topology, nonbondedMethod=PME,
                                 nonbondedCutoff=1*nanometer, constraints=HBonds)
    stage = tdb.db("CREATING INTEGRATOR")
    integrator = LangevinMiddleIntegrator(TEMP, 0.2/picosecond, 0.002*picoseconds) # NVT
    simulation = Simulation(pdb.topology, system, integrator,platform)
    stage = tdb.db("SETTING POSITIONS")
    simulation.context.setPositions(pdb.positions)
    simulation.context.setVelocitiesToTemperature(TEMP)
    system.addForce(MonteCarloBarostat(PRES, TEMP))
    simulation.context.reinitialize(preserveState=True)
    stage = tdb.db("MINIMIZING ENERGY")
    if mini:
      simulation.minimizeEnergy(mini) # minimize so it doesnt explode
      out_position = simulation.context.getState(getPositions=True,enforcePeriodicBox=True).getPositions()
      PDBFile.writeFile(pdb.topology, out_position, open(f"minimized_{outfile}.pdb", 'w'))
    #simulation.reporters.append(PDBReporter('output.pdb', 10))
    stage = tdb.db("SETTING STATE REPORTER")
    simulation.reporters.append(XTCReporter(f'{outfile}.xtc', 10))
    SDR = StateDataReporter(f'{outfile}.csv', 10, step=True,
            potentialEnergy=True, temperature=True,volume=True)
    simulation.reporters.append(SDR) # write out to csv
    ################################## IF EQ
    stage = tdb.db("RUNNING SIM")
    counter = int()
    out_energies = [] # TODO: BAD MEM LEAK
    EQ_flag = True
    while EQ_flag:
      state_0 = simulation.context.getState(getEnergy=True).getPotentialEnergy()
      #print(state_0)
      counter += 1
      if counter > max_steps:
        break
      #integrator.step(n_steps) # run for N steps
      simulation.step(n_steps) # run for N steps
      # now check values
      state_next = simulation.context.getState(getEnergy=True).getPotentialEnergy()
      diff = np.abs(state_next - state_0)
      out_energies.append(state_next)
      #print("STEP",counter,"DIF",diff)
      stage = tdb.db(f"STEP: {counter*n_steps}, DIF: {diff}")
      #SDR.report(simulation,simulation.context.getState())
      if diff < err_tol:
        stage = tdb.db("FINISHED EQ")
        EQ_flag = False
    ##################################
    out_position = simulation.context.getState(getPositions=True,enforcePeriodicBox=True).getPositions()
    PDBFile.writeFile(pdb.topology, out_position, open(f"{outfile}.pdb", 'w'))
    #PDBFile.writeFooter(pdb.topology, open(f"{outfile}.pdb", 'w'))
    stage = tdb.db("PASSING TO MDANALYSIS")
    temp = md.Universe(pdb)
    #stage = tdb.db(out_position[:3])
    for ind,(old,new) in enumerate(zip(temp.atoms.positions,out_position)):
        temp.atoms.positions[ind] = new.x*10,new.y*10,new.z*10
    temp.atoms.write(f"{outfile}.pdb")
  except Exception as exc:
    print(exc,f"\n{debug_msg} FAILED AT STAGE: {stage}")
  return out_energies

def OLD_simulate_EQ(pdbfile:str,ff:str='implicit',outfile:str=None,mini:float=1e-04,
                plataeu_check:int=None,err_tol:float=100,max_steps:int=10000,debug:bool=True):
  """
  AD 4/2/26 ICXC NIKA
  -------------------
  reads in a pdb file and adds missing atoms and residues.
  will also add box and stuff..

  :param pdbfile: path/to/file/name.pdb
  :param outfile: path/to/outputfile/name.pdb and .xtc files, EQ.pdb if None
  :param ff: solvent forcefield to use, 'implicit' for gb2 'explicit' for tip3p
  :param mini: energy minimize to this tolerance, if None, then dont min at all
  :param plataeu_check: step to check whether energy has plateaued and to stop sim
  :param max_steps: maximum nuber of steps to run EQ
  :param err_tol: min difference between plateu_checks
  """
  debug_msg = "# [ SIM EQ ]:"
  tdb = debugger(debug_msg,tp=debug)
  ##################################
  TEMP = 293.15*kelvin
  PRES = 1*bar
  err_tol = err_tol * kilojoules_per_mole
  ##################################
  if not outfile:
    outfile = "EQ"
  if not plataeu_check:
    n_steps = 1
  else:
    n_steps = plataeu_check
  try:
    stage = tdb.db("READ PDB")
    pdb = PDBFile(pdbfile) # load up Mr. PDB
    stage = tdb.db(f"USING PDB: {pdbfile}, BOX VECS:{pdb.topology.getPeriodicBoxVectors()}")
    stage = tdb.db("GET PLATFORM")
    platform = Platform.getPlatformByName('CPU')
    if ff == 'implicit':
      forcefield = ForceField('amber14-all.xml', 'implicit/gbn2.xml') # use implicit solvent to speed things up
    else:
      forcefield = ForceField('amber14-all.xml','amber14/tip3pfb.xml')
    # this is a bad idea bc we wont have any salt...
    stage = tdb.db("CREATING SYSTEM")
    system = forcefield.createSystem(pdb.topology, nonbondedMethod=PME,
                                 nonbondedCutoff=1*nanometer, constraints=HBonds)
    stage = tdb.db("CREATING INTEGRATOR")
    integrator = LangevinMiddleIntegrator(TEMP, 0.2/picosecond, 0.002*picoseconds) # NVT
    simulation = Simulation(pdb.topology, system, integrator,platform)
    stage = tdb.db("SETTING POSITIONS")
    simulation.context.setPositions(pdb.positions)
    simulation.context.setVelocitiesToTemperature(TEMP)
    system.addForce(MonteCarloBarostat(PRES, TEMP))
    simulation.context.reinitialize(preserveState=True)
    stage = tdb.db("MINIMIZING ENERGY")
    if mini:
      simulation.minimizeEnergy(mini) # minimize so it doesnt explode
      out_position = simulation.context.getState(getPositions=True,enforcePeriodicBox=True).getPositions()
      PDBFile.writeFile(pdb.topology, out_position, open(f"minimized_{outfile}.pdb", 'w'))
    #simulation.reporters.append(PDBReporter('output.pdb', 10))
    stage = tdb.db("SETTING STATE REPORTER")
    simulation.reporters.append(XTCReporter(f'{outfile}.xtc', 10))
    SDR = StateDataReporter(f'{outfile}.csv', 10, step=True,
            potentialEnergy=True, temperature=True,volume=True)
    simulation.reporters.append(SDR) # write out to csv
    ################################## IF EQ
    stage = tdb.db("RUNNING SIM")
    counter = int()
    out_energies = [] # TODO: BAD MEM LEAK
    EQ_flag = True
    while EQ_flag:
      state_0 = simulation.context.getState(getEnergy=True).getPotentialEnergy()
      #print(state_0)
      counter += 1
      if counter > max_steps:
        break
      #integrator.step(n_steps) # run for N steps
      simulation.step(n_steps) # run for N steps
      # now check values
      state_next = simulation.context.getState(getEnergy=True).getPotentialEnergy()
      diff = np.abs(state_next - state_0)
      out_energies.append(state_next)
      #print("STEP",counter,"DIF",diff)
      stage = tdb.db(f"STEP: {counter*n_steps}, DIF: {diff}")
      #SDR.report(simulation,simulation.context.getState())
      if diff < err_tol:
        stage = tdb.db("FINISHED EQ")
        EQ_flag = False
    ##################################
    out_position = simulation.context.getState(getPositions=True,enforcePeriodicBox=True).getPositions()
    PDBFile.writeFile(pdb.topology, out_position, open(f"{outfile}.pdb", 'w'))
    #PDBFile.writeFooter(pdb.topology, open(f"{outfile}.pdb", 'w'))
    stage = tdb.db("PASSING TO MDANALYSIS")
    temp = md.Universe(pdb)
    #stage = tdb.db(out_position[:3])
    for ind,(old,new) in enumerate(zip(temp.atoms.positions,out_position)):
        temp.atoms.positions[ind] = new.x*10,new.y*10,new.z*10
    temp.atoms.write(f"{outfile}.pdb")
  except Exception as exc:
    print(exc,f"\n{debug_msg} FAILED AT STAGE: {stage}")
  return out_energies

def simulate_ANNEAL(pdbfile:str,ff:str='implicit',outfile:str=None,n_anneal_steps=10,mini:float=1e-01,
                    temp_range:list=None,write_out_every:int=None,debug:bool=True):
    """
    AD 4/2/26 ICXC NIKA
    -------------------
    reads in a pdb file and adds missing atoms and residues.
    will also add box and stuff..
    
    :param pdbfile: path/to/file/name.pdb
    :param outfile: path/to/outputfile/name.pdb and .xtc files, EQ.pdb if None
    :param ff: solvent forcefield to use, 'implicit' for gb2 'explicit' for tip3p
    :param mini: energy minimize to this tolerance, if None, then dont min at all
    :param temp_range: temperature range to anneal over, if None, set to RT
    """
    debug_msg = "# [ SIM ANNEAL ]:"
    tdb = debugger(debug_msg,tp=debug)
    ##################################
    TEMP = 293.15*kelvin
    PRES = 1*bar
    if not temp_range:
        temp_range = [TEMP for i in range(10)]
    ##################################
    if not outfile:
        outfile = "ANNEAL"
    if not write_out_every:
        write_out_every = int(n_anneal_steps / 100)
    
    try:
        stage = tdb.db("READ PDB")
        pdb = PDBFile(pdbfile) # load up Mr. PDB
        # if no periodic box, then create one
        bvecs = pdb.topology.getPeriodicBoxVectors()
        #print(bvecs)
        if not bvecs: #)# is None:
            stage = tdb.db(f"YOUR PDB DIDNT HAVE PERIODIC BOX VECS, ADDED THEM NOW: {bvecs}")
            #TODO:
        stage = tdb.db("GET PLATFORM")
        platform = Platform.getPlatformByName('CPU')
        if ff == 'implicit':
            forcefield = ForceField('amber14-all.xml', 'implicit/gbn2.xml') # use implicit solvent to speed things up
        else:
            forcefield = ForceField('amber14-all.xml','amber14/tip3pfb.xml')#
        # this is a bad idea bc we wont have any salt...
        stage = tdb.db("CREATING SYSTEM")
        system = forcefield.createSystem(pdb.topology,nonbondedMethod=PME,
                                     nonbondedCutoff=1*nanometer, constraints=HBonds)
        stage = tdb.db("CREATING INTEGRATOR")
        integrator = LangevinMiddleIntegrator(TEMP, 0.4/picosecond, 0.004*picoseconds) # NVT
        simulation = Simulation(pdb.topology, system, integrator,platform)
        system.addForce(MonteCarloBarostat(PRES,TEMP))
        simulation.context.reinitialize(preserveState=True)
        stage = tdb.db("SETTING POSITIONS")
        simulation.context.setPositions(pdb.positions)
        simulation.context.setVelocitiesToTemperature(TEMP)
        if mini:
            stage = tdb.db("MINIMIZING ENERGY")
            simulation.minimizeEnergy(mini) # minimize so it doesnt explode
        #simulation.reporters.append(PDBReporter('output.pdb', 10))
        stage = tdb.db("SETTING STATE REPORTER")
        XTC = XTCReporter(f'{outfile}.xtc', write_out_every)
        simulation.reporters.append(XTC)
        SDR = StateDataReporter(f'{outfile}.csv', write_out_every, step=True,
                                potentialEnergy=True, temperature=True,volume=True)
        simulation.reporters.append(SDR) # write out to csv
        ##################################
        stage = tdb.db("RUNNING SIM")
        counter = int()
        out_energies = [] # TODO: BAD MEM LEAK

        for ind,t_val in enumerate(temp_range):
            # TODO: add data reporter for each temp to print indvid traj
            stage = tdb.db(f"STEP: {ind*n_anneal_steps}, TEMP: {t_val}")
            simulation.context.setParameter(MonteCarloBarostat.Temperature(), t_val*kelvin)
            integrator.setTemperature(t_val*kelvin) # decrease temp
            simulation.step(n_anneal_steps) # run for N steps
            #XTC.report(simulation,simulation.context.getState(getPositions=True).getPositions())
        ##################################
        out_position = simulation.context.getState(getPositions=True).getPositions()
        PDBFile.writeFile(pdb.topology, out_position, open(f"{outfile}.pdb", 'w'))
    except Exception as exc:
        print(exc,f"\n{debug_msg} FAILED AT STAGE: {stage}")
    return 

