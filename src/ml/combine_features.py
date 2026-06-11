import numpy as np
#import torch
#from torch.utils.data import Dataset, DataLoader
#from tae import *
from utils import *
import glob
#from custom_dataset import *
#####
#t_data = custom_dataset(file_directory="../../KA/training_data/")
#dataset = Dataloader(t_data)
## so he used PEr-particle trajectories
# i.e. num_traj x len_traj x num_features
# so i will load on to the ramerino
past = [] #np.array([])
future = [] #np.array([])
data = []#np.array([])
#for particle in range(4096):
for ind,name in enumerate(glob.glob("../../KA/training_data/*npy")[:10]):
	traj = np.load(name)[:,:3277,:]
	print("loaded traj",ind)
	data.append(traj) #= np.hstack((data,traj))
data = np.array(data)
t1 = data[0][0]
data = data.reshape(10*99,3277,200)
print(data.shape)
t2 = data[0]
print("test",np.all(t1==t2))

