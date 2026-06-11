# AD 2.17.2026 ICXC NIKA
import numpy as np
import glob 
import pathlib
from torch.utils.data import Dataset, DataLoader
from torch import from_numpy
#############
"""
This is a class for a dataset/dataloader 
that is to be entirely held within RAM ...
this is a bad idea, unless you have a small 
data size, which is relative in itself. My
computer has 4GB of RAM so maybe youre 
different. this function also calls your closest
relative and emails them a string of random
numbers.
"""

def traj2transitionpair(traj,lagtime:int=1):
    """
    Transform the time-sequence trajectory into the transition pairs with given lagtime

    Parameters
    ----------
    traj: list-like, shape: (num_trajs, )(length_traj, num_features)
        The ensemble of trajectories used to create time lagged dataset.
    lagtime: int, default=1
        The lag time to construct the transition pairs, default unit is the frame
    ----------
    """
    try:
        len(traj.shape) == 3
    except:
        ValueError("The input data should have 3 dimensions;")
    # TODO: MAKE THIS NORMAL
    _pastdata = []
    _futuredata = []
    for i in range(len(traj)):
        for j in range(len(traj[i])-lagtime):
            _pastdata.append(traj[i][j])
            _futuredata.append(traj[i][j+lagtime])
    return torch.from_numpy(np.array(_pastdata)), torch.from_numpy(np.array(_futuredata))


class in_mem_dataset:
    """
    Takes a directory with
    .npy feature vectors:
    frames x particles x features 
    creates time-lagged pairs
    """
    def __init__(self,directory:str="./",file_slice:list=None,debug:bool=True):
        """
        :param directory: the dir containing the feature vectors. Assumed to be in *.npy format
        :param file_slice: indices if we want to slice each .npy file. i.e. you only want to use a certain number of particles.
        """
        # TODO: add print to debug file print(debug_msg,file=out.log)
        self.direct = directory # what do you think this means? do you want me to write everything down? im running out of spac
        self.files = glob.glob(self.direct) # glob it 
        self.n_files = len(self.files)
        self.file_slice = file_slice # indices if we want to slice each .npy file.. like
          # like, maybe you only want to use a certain number of particles or sumtin
        self.debug = debug # this is uh,, if you want to print stuff
        self.debug_msg = "# [ IN MEM DATASET ]:"

    def __str__(cls):
        for name in self.files:
            print(name)
        return
    
    def __len__(cls):
        return cls.n_files
    
    def build(cls,lag:int=1,debug=None):
        """
        build the dataset... duh
        ------------------------
        :param lag: if specified, this will build the time-lagged dataset using get_lag()
        :param debug: see get_lag()
        """
        if lag:
            past,future = cls.get_lag(lag=lag,debug=debug)
            dataset = Dataloader(iter(zip(from_numpy(past),from_numpy(future)))) 
            return Dataset(dataset)
        else:
            # dude, make it yourself
            # TODO: if they (me) dont need to create lagged dataset 
            return 
        
    def get_lag(cls,lag:int=1,debug=None):
        """
	takes the globbed files from __init__
	and then chops them into time-lagged pairs
	---------------
	files are in .npy format and are of shape:
        frames x particles x features
        :param lag: lagtime (in frames) to use to split your data.. hopefully you remember your frame interval?
        :param debug: whether or not to print out information, will use file if speficied, otherwise stdout
        TODO: ^ that lol
	"""
        test_file = np.load(cls.files[0])
        n_frames,n_particles,n_features = test_file.shape
        if debug:
            print(f"{cls.debug_msg} FILES: NUM FRAMES:{n_frames}\tNUM PARTICLES:{n_particles}\tNUM FEATURES:{n_features}")
            #print(f"{cls.debug_msg} OUT FILES SHAPE: {t_z}\t{t_y}\t{t_z}")
        # now, we pre-allocate... this might uh, use too much RAM but IDK, also IDC
        time_out = np.empty(shape=(int(n_files*n_frames*n_particles),n_features))
        time_tau_out = np.empty(shape=(int(n_files*n_frames*n_particles),n_features))
        for ind,files in enumerate(names):
            # for each file
            tmp = np.load(files)
            # TODO: VECTORIZE,,, OR NUMBA IF IM LAZY so far ~50s for ~10GB of dator
            #frame_count = int()
            for frame in range(len(tmp)-lag):
                #frame_count += 1 am i stupid
                for particle in range(len(tmp[0])):
                    time_out[frame+particle] = tmp[frame][particle]
                    time_tau_out[frame+particle] = tmp[frame+lag][particle]
                if debug:
                    print(f"{cls.debug_msg} FINISHED FILE",ind,"NAME",files)
        ## FINISHED
        return time_out, time_tau_out

