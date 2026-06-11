import MDAnalysis as md
import numpy as np
import matplotlib.pyplot as plt
from MDAnalysis.transformations import NoJump
import pandas as pd
from pathlib import Path
###
def get_propensity(names:list,start_file:str=None,tau:int=10,out_name:str=None,sig:list=[1,0.8,0.88],bond_breaking:bool=True,unwrap:bool=True,to_output:str="A",top:str=None):
    """
    function to calculate dynamic propensity
    IT SUCKS!
    i need to make it a class to be tbh with you
    ------ propensity background ------
    https://arxiv.org/pdf/2210.16623
    !!! REQUIRES MDANALYSIS !!!
    ---------------
    start_file : starting coordinates;
    names : list of file names to calculate propensity from;
    tau : frame to consider, remember it has units of saved_frame_time*tau;
    sig : list of the interation distances (in sigmas) between particle types;
    e.g. for a KA mixture sig_alpha-alpha = 1, and sig_alpha-beta = 0.8, sig_beta-beta = 0.88;
    so far it only works for 2-particle mixtues but whatever...
    if the third interaction is not specified we will set it accroding to berethelot rules
    creates a dictionary with 1-1 = sig[0], 1-2 = sig[1], 2-2 = sig[2] okay; <-- not true
    """
    ## preamble set-up
    if not out_name == "out":
        out_name = f"propensity_{Path(names[0]).stem}_tau_{tau}"
        print("you uh, didnt name your output file...\nmoron\n\n")
        print(f"I will name it for you okay?\ni named it:\n{out_name}")
    if not top:
      #if no topology, then use the uhh. trajectory as topology
      topology = names[0]
      if not start_file:
          #start_file = md.Universe(topology,names[0],topology_format="LAMMPSDUMP")
          start_file = md.Universe(names[0])
      # and add particle types in
      # need to change this later
      start_file.add_TopologyAttr('types')
      start_file.atoms.types = [str(i) for i in np.hstack([np.ones([3277],dtype=int),2*np.ones([819],dtype=int)])]
      start_file.add_TopologyAttr('ids')
      start_file.atoms.ids = [str(i) for i in np.arange(4096,dtype=int)]

    else:
      topology = top
      start_file = md.Universe(start_file,format="LAMMPSDUMP")
    #if you dont have a starting reference then uh thats okay
    if len(names) < 5:
      print("your number of iso-configurational trajectories is kind of,, uhh, small")

    ### TEST to make sure the starting frames are the same (per def. of propensity)
    # this takes too long
    """    tmp = md.Universe(topology,names[-1],topology_format="LAMMPSDUMP").atoms.positions
    if True == np.all(start_file.atoms.positions == tmp):
       print("heads up.. the first frame of the first and last iso-config have different coordinates")
    del tmp"""
    if bond_breaking: C_B = True
    if len(sig) < 3:
      sig.append((sig[0]*sig[1])**(0.5))
    ## now we create a dictionary of our sigmas
    sig.append(sig[2]) # create redundancy for 1-2 and 2-1
    sig_dict = dict(zip(['11','12','22','21'],sig))
    #####
    #s = md.Universe(start_file,format='LAMMPSDUMP')
    #s = md.Universe(start_file,format='LAMMPSDUMP')
    #s.trajectory[-1]
    # not truestart_pos = s.select_atoms('type 1')
    #start_pos = start.positions

    if C_B:
        #id_list = [s.select_atoms(f"type 1 and (sphzone 1.4 id {i})").ids for i in start_pos.ids]
        # try with using sigma AB
        B_j = '2'
        A_j = '1'
        id_list = []
        for atom in start_file.atoms:
          # select the center atom id
          atom_sig = atom.type[0]
          #select type A atoms
          A = set(start_file.select_atoms(f"type 1 and (sphzone {1*(1.4*sig_dict[atom_sig+A_j])} id {atom.id})").ids)
          # select type B atoms
          B = set(start_file.select_atoms(f"type 2 and (sphzone {1*(1.4*sig_dict[atom_sig+B_j])} id {atom.id})").ids)
          # then perform a secondary selection to filter out the smaller zone
          id_list.append(A.union(B))
          #id_list.append(ids)

    iso_list = [[] for i in range(1,len(names)+1)]

    for ind,name in enumerate(names):
        #u = md.Universe(topology,name,topology_format='LAMMPSDUMP')
        #u.dimensions = [100,100,100,90,90,90]
        if not top:
            u = md.Universe(name)
            u.add_TopologyAttr('types')
            u.atoms.types = [str(i) for i in np.hstack([np.ones([3277],dtype=int),2*np.ones([819],dtype=int)])]
            u.add_TopologyAttr('ids')
            u.atoms.ids = [str(i) for i in np.arange(u.atoms.n_atoms,dtype=int)]
        else:
            u = md.Universe(topology,name,topology_format='LAMMPSDUMP')
        #atoms = u.select_atoms('type 1')
        if unwrap:
          transform = NoJump()
          u.trajectory.add_transformations(transform)
        #must iterate over all previous frames for successful transform
        cnt = int()
        print('Starting with frame:',u.trajectory.frame)
        print("total length is",u.trajectory)
        print("tau is",tau)
        for ts in u.trajectory[:tau]:
          # have to loop through to apply transform
            if u.trajectory.frame == tau-1:
                if C_B:
                        #new_id_list = [u.select_atoms(f"type 1 and (sphzone 1.7 id {i})").ids for i in start_pos.ids]
                        # try with using sigma AB
                        new_id_list = []
                        for atom in u.atoms:
                          atom_sig = atom.type[0]
                          #select type A atoms
                          A = set(u.select_atoms(f"type 1 and (sphzone {1*(1.7*sig_dict[atom_sig+A_j])} id {atom.id})").ids)
                          # select type B atoms
                          B = set(u.select_atoms(f"type 2 and (sphzone {1*(1.7*sig_dict[atom_sig+B_j])} id {atom.id})").ids)
                          # then perform a secondary selection to filter out the smaller zone
                          new_id_list.append(A.union(B))
                          # then perform a secondary selection to filter out the smaller zone
                          #new_id_list = [u.select_atoms(f"sphzone {1.7*sig_dict[A+B_i.type[0]]} id {idx}").ids for B_i in B]
                          #new_id_list = [u.select_atoms(f"type 1 and (sphzone 1.36 id {i})").ids for i in start_pos.ids]
                        for orig,sele in zip(id_list,new_id_list):
                          # now find the particles that escaped the spherical zone
                          #iso_list[ind].append(len(set(sele)&set(orig))/len(orig))
                          iso_list[ind].append(len(sele&orig)/len(orig))
                else:
                    for i,pos in enumerate(atoms.positions):
                        iso_list[ind].append(np.linalg.norm(pos-start_pos[i].position))

                print('Took propensity for frame',u.trajectory.frame)
            cnt += 1
        #print(f"transformed {ind} traj.. ")
        #u.trajectory[tau].frame

        #for i,pos in enumerate(atoms.positions):
        #    iso_list[ind].append(np.linalg.norm(pos-start_pos[i].position)**2)
        u = None
        atoms = None
        transform = None
    #print(iso_list[1])
    names = [f"r_{i}" for i in range(1,len(names)+1)]
    iso_dat = pd.DataFrame()#iso_list,columns=names)
    for name,col in zip(names,iso_list):
        iso_dat[name] = pd.Series(col)

    print('finished calc')
    #print(iso_dat)
    iso_dat.to_csv(f'{out_name}.csv',index=False)
    ####
    output_propensity = []
    output_propensity_std = []
    output_propensity_var = []
    for i in range(len(iso_dat)):
        output_propensity.append(iso_dat.iloc[i,::].mean())
        output_propensity_std.append(iso_dat.iloc[i,::].std())
        output_propensity_var.append(iso_dat.iloc[i,::].var())
    ####
    #return iso_dat
    return np.array(output_propensity), np.array([output_propensity_std,output_propensity_var])
#
def av_iso_list(inp):
    """
    Takes in a NxM pd DataFrame
    and returns the row-wise mean
    returns an Nx1 array
    """
    output_df = []
    for i in range(len(inp)):
        output_df.append(inp.iloc[i,::].mean())
    return output_df

def Y_get_gauss_kernel(traj:str,frames:list=[10,2500,100],name:str="out",top:str=None,save:bool=True):
    """
    Function copied from YUNRUI QIU
    _______________________________
    name : trajectory name
    top: trajectory topology (if you want)
    frames: frame slice to use [ [start,stop), step ]
    """
    #from numba import njit
    from MDAnalysis.analysis.distances import distance_array,dist
    import numpy as np
    from tqdm import trange
    ### Define the gaussian kernel (im pretty sure this is a really bad way
    # of doing this)
    #@njit yeah I doubt this does anything
    def distance_to_radial_features(distance, a, b, c, sigma_a, sigma_b, sigma_c):

        _features = np.zeros(int(len(a)+len(b)+len(c)))
        _features[:len(a)] = np.exp(-(a - distance)**2 / 2 / sigma_a**2)
        _features[len(a):int(len(a)+len(b))] = np.exp(-(b - distance)**2 / 2 / sigma_b**2)
        _features[int(len(a)+len(b)):int(len(a)+len(b)+len(c))] = np.exp(-(c - distance)**2 / 2 / sigma_c**2)
        return _features
    ## now we move on to the calculation
    if top:
        traj = md.Universe(f"{top}.lammpstrj",f"{traj}.dcd",topology_format='LAMMPSDUMP').trajectory
    #traj = md.Universe(f"{name}.xtc").trajectory
    else:
        traj = md.Universe(traj).trajectory
    if name =="out":
        print("WARNING\nyou did not specify a filename to save to\n")
        print("Defaulting to - out.npy - this will overwrite any existing files\n")
        print("if youre fast enough you can Ctrl C out and ammend your mistakes")
        print("Hahah loser")
        name = f"{Path(names[0]).stem}_features"
    ###
    xyz = traj.timeseries()
    box_size_x = traj.ts.dimensions[0]

    a = np.linspace(start=0.5, stop=2.0, num=60, endpoint=False)
    b = np.linspace(start=2.0, stop=3.0, num=20, endpoint=False)
    c = np.linspace(start=3.0, stop=5.0, num=20, endpoint=False)
    a = a+1.5/50
    b = b+1/20
    c = c+2/20
    sigma_a = 0.025
    sigma_b = 0.05
    sigma_c = 0.1
    radial_features = []
    # WHY DOES HE ONLY PICK THE FIRST 20 FRAMES??????
    for idx_frame in trange(frames[0],frames[1],frames[2],desc="frame"):
        _grid = md.lib.nsgrid.FastNS(cutoff=traj.ts.dimensions[0]/2,coords=xyz[:, idx_frame, :].astype(np.float32),box=traj.ts.dimensions, pbc=True)
        grid = _grid.self_search()
        _contact = grid.get_pair_distances(); _idx = grid.get_pairs()
        a_radial_features = np.zeros((4096, 100)); b_radial_features = np.zeros((4096, 100))
        for i in range(len(_idx)):
            _radial_feature = distance_to_radial_features(distance=_contact[i], a=a, b=b, c=c, sigma_a=sigma_a, sigma_b=sigma_b, sigma_c=sigma_c)
            if _idx[i, 0] > 3276 and _idx[i, 1] > 3276:
                b_radial_features[_idx[i, 0]] += _radial_feature
                b_radial_features[_idx[i, 1]] += _radial_feature
            elif _idx[i, 0] < 3277 and _idx[i, 1] < 3277:
                a_radial_features[_idx[i, 0]] += _radial_feature
                a_radial_features[_idx[i, 1]] += _radial_feature
            elif _idx[i, 0] > 3276 and _idx[i, 1] < 3277:
                a_radial_features[_idx[i, 0]] += _radial_feature
                b_radial_features[_idx[i, 1]] += _radial_feature
            elif _idx[i, 0] < 3277 and _idx[i, 1] > 3276:
                a_radial_features[_idx[i, 1]] += _radial_feature
                b_radial_features[_idx[i, 0]] += _radial_feature
            stack = np.hstack((a_radial_features, b_radial_features))
        radial_features.append(stack)
    np.save(f"{name}.npy",radial_features)
    return

def get_gauss_kernel(traj:str,frames:list=[10,2500,100],name:str="out",to_unwrap:bool=True,top:str=None,save:bool=True):
    """
    get gaussian kernel via unwrapping
    need to modify to make into a class
    https://docs.mdanalysis.org/stable/documentation_pages/
    analysis/base.html#MDAnalysis.analysis.base.AnalysisFromFunction.results.timeseries
    """
    from MDAnalysis.lib.distances import capped_distance
    import numpy as np
    from numba import njit
    from tqdm import trange
    #
    @njit
    def distance_to_radial_features(distance, a, b, c, sigma_a, sigma_b, sigma_c):
        _features = np.zeros(int(len(a)+len(b)+len(c)))
        _features[:len(a)] = np.exp(-(a - distance)**2 / 2 / sigma_a**2)
        _features[len(a):int(len(a)+len(b))] = np.exp(-(b - distance)**2 / 2 / sigma_b**2)
        _features[int(len(a)+len(b)):int(len(a)+len(b)+len(c))] = np.exp(-(c - distance)**2 / 2 / sigma_c**2)
        return _features
    a = np.linspace(start=0.5, stop=2.0, num=60, endpoint=False)
    b = np.linspace(start=2.0, stop=3.0, num=20, endpoint=False)
    c = np.linspace(start=3.0, stop=5.0, num=20, endpoint=False)
    a = a+1.5/50
    b = b+1/20
    c = c+2/20
    sigma_a = 0.025
    sigma_b = 0.05
    sigma_c = 0.1
    ########################### FIX TOPOLOGY
    u = md.Universe(traj)
    ### fix topology
    u.add_TopologyAttr('types')
    u.atoms.types = [str(i) for i in np.hstack([np.ones([3277],dtype=int),2*np.ones([819],dtype=int)])]
    u.add_TopologyAttr('ids')
    u.atoms.ids = [str(i) for i in np.arange(4096,dtype=int)]
    ##########################
    max_cutoff = u.dimensions[0]/2
    radial_features = []
    if to_unwrap:
        transform = NoJump()
        u.trajectory.add_transformations(transform)
    for ts in u.trajectory:
        print("using frame",ts)
        #u.trajectory[idx_frame]
        #radial_features = []
        # allocate our feature vectors
        a_radial_features = np.zeros((4096, 100)); b_radial_features = np.zeros((4096, 100))
        # for each atom in the frame
        for atom in u.atoms.ids:
            # then, for all other atoms of type X
            for type_of_atom_to_get_distance in np.unique(u.atoms.types):
                # select them
                #configuration = u.select_atoms(f"type {type_of_atom_to_get_distance}")
                configuration = u.select_atoms(f"type {type_of_atom_to_get_distance} and (not id {atom})")
                # and our original atom
                ref = u.select_atoms(f"id {atom}")
                # then get distances
                pairs, distances = capped_distance(ref, configuration,max_cutoff, return_distances=True,method='nsgrid')
                # for the resulting distances between the reference atom and the config
                for distance_from_ref_to_atom_i in distances:
                    # take the gaussian kernel
                    t = distance_to_radial_features(distance=distance_from_ref_to_atom_i, a=a, b=b, c=c,
                                                    sigma_a=sigma_a, sigma_b=sigma_b, sigma_c=sigma_c)
                    # based on what type we measured against, append to this
                    if type_of_atom_to_get_distance == '1':
                        a_radial_features[atom] += t
                    else:
                        b_radial_features[atom] += t
            tmp = np.hstack((a_radial_features,b_radial_features))
        radial_features.append(tmp)
    np.save(f"{name}.npy",radial_features)
    return
