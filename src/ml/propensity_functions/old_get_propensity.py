# takes lammpstrj inputs, unwraps them
# then uses bond-breaking propensity
# and spits into a csv (dumb)

# total trash... need to fix
temp = '0.44'
tau = 400
names = [f'KA_ICE_{i}_t{temp}.lammpstrj' for i in range(1,31)]
start = 'KA_t0.5_ICE_start.lammpstrj' #f'KA_nvt_t{temp}_final.lammpstrj'
C_B = True
#########
#@njit
def get_propensity(start_file:str,names:list):
    s = md.Universe(start,format='LAMMPSDUMP')
    #s.trajectory[-1]
    start_pos = s.select_atoms('type 1')
    #start_pos = start.positions
    three_d = True
    two_d = True
    if C_B:
        id_list = [s.select_atoms(f"type 1 and (sphzone 1.4 id {i})").ids for i in start_pos.ids]
        
    iso_list = [[] for i in range(1,31)]
    for ind,name in enumerate(names):
        u = md.Universe(name,format='LAMMPSDUMP')
        atoms = u.select_atoms('type 1')
        transform = NoJump()
        u.trajectory.add_transformations(transform)
        #must iterate over all previous frames for successful transform
        cnt = int()
        for ts in u.trajectory[:tau]:
            if u.trajectory.frame == tau-1:
                if C_B:
                        new_id_list = [u.select_atoms(f"type 1 and (sphzone 1.7 id {i})").ids for i in start_pos.ids]
                        for orig,sele in zip(id_list,new_id_list):
                            iso_list[ind].append(len(set(sele)&set(orig))/len(orig))
                else:
                    for i,pos in enumerate(atoms.positions):
                        iso_list[ind].append(np.linalg.norm(pos-start_pos[i].position))
                    
                print('using frame',u.trajectory.frame)
            cnt += 1
        print(f"transformed {ind} traj.. ")
        #u.trajectory[tau].frame
        print('using frame',u.trajectory.frame)
        #for i,pos in enumerate(atoms.positions):
        #    iso_list[ind].append(np.linalg.norm(pos-start_pos[i].position)**2)
        u = None
        atoms = None
        transform = None
    #print(iso_list[1])
    names = [f"r_{i}" for i in range(1,31)]
    iso_dat = pd.DataFrame()#iso_list,columns=names)
    for name,col in zip(names,iso_list):
        iso_dat[name] = pd.Series(col)
        
    print('finished calc')
    #print(iso_dat)
    iso_dat.to_csv(f'propensity_t{temp}_tau_{tau}.csv',index=False)
