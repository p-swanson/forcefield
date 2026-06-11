# AD 3.2.2026 ICXC NIKA
import numpy as np
import glob
import pathlib
from torch.utils.data import Dataset, DataLoader,TensorDataset
################### TODO: FIX
from torch import from_numpy
from torch import device
from torch.cuda import is_available as cuda_is_available
from torch import set_default_device
###################
import torch
import time
#############
"""
CHANGELOG:
3/2/26 built
TODOLOG:
read from h5py file!!!!!!!!!!!!
add option to read from .xz file
"""
#############
"""
This is a class for a custom dataset/dataloader
that returns a pair of lag-timmed data
it ustilizes numpy's memmap
(https://numpy.org/doc/stable/reference/generated/numpy.memmap.html#numpy.memmap)
ability to efficiently load sections of the time-lagged data
from single arrays
"""
class custom_dataset(Dataset):
    """
	Dataset for pre-crafted feature vectors
	assumes that time, and time-lagged data
    are stored in separate files
    --- parameters ---
	file_directory: path/to/directory where data is located
	lagtime: lagtime (in frames) to use when fetching the
	feature vectors. this depends on how you saved the feature vectors
	so maybe think ahead okay you moron
	----- NOTE ------
	we (me) assume that your feature vectors are in a single giant numpy .npy file
	with dimensions (n_frames x n_particles,n_features)
	--- WARNING ---
	any file in 'file_directory' with .npy extension will be used
	"""
    def __init__(self,time_t_file:str,time_ttau_file:str,file_size:int,lagtime:int=1,file_directory:str="./"):
        """
        see above
	    """
        self.lagtime = lagtime
        self.file_directory = file_directory
        self.time_t_file = time_t_file
        self.time_tau_file = time_ttau_file
        self.file_names = [self.time_tau_file,self.time_t_file]
        self.file_num = len(self.file_names)
        # too large t_file = np.load(self.file_names[0])# to get size
        self.particle_index = int()
        # same
        self.traj_length = 20#len(t_file)
        self.use_new_traj = True
        self.file_index = int()
        self.traj_index = int()
        #self.num_particles = len(t_file[0][:3277])
        """ WILL CHANGE THIS TO BE ADJUSTABLE LATER """
        self.size = file_size#self.file_num*self.num_particles*int(self.traj_length-self.lagtime)
        #self.use_new_traj = True
        #del t_file
        self.rando_ = np.random.randint(0,self.size)
        self.epoch_ = int()
	
    def __len__(self):
        #return self.size
        """return single pair per traj"""
        return self.size

    def __getitem__(self,idx):
        # there has to be a better way to do this
        """
        time_t = np.load()
        time_tau = np.load()
        """
        return np.copy(np.load(self.time_t_file,mmap_mode="r")[idx]),np.copy(np.load(self.time_tau_file,mmap_mode="r")[idx])
