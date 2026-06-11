import pandas as pd
import os
import torch
from torch.utils.data import Dataset
import numpy as np
import glob
from utils import *

class custom_dataset(Dataset):
	"""
	Dataset for pre-crafted feature vectors
	--- parameters ---
	file_directory: path/to/directory where data is located
	lagtime: lagtime (in frames) to use when fetching the
	feature vectors. this depends on how you saved the feature vectors
	----- NOTE ------
	we (me) assume that your feature vectors are in a numpy .npy file
	with dimensions (n_frames,n_particles,n_features) and each .npy is
	a different independent trajectory
	--- WARNING ---
	any file in 'file_directory' with .npy extension will be used
	"""
	def __init__(self,lagtime:int=1,file_directory:str="./"):
		"""
		see above
		"""
		self.lagtime = lagtime
		self.file_directory = file_directory
		self.file_names = glob.glob(f"{self.file_directory}*npy")
		self.file_num = len(self.file_names)
		t_file = np.load(self.file_names[0])# to get size
		# this is a bad way of doing this but
		# I want to load a file, then iterate through the pairs
		self.particle_index = int()
		# same
		self.traj_length = len(t_file)
		self.file_index = int()
		self.traj_index = int()
		self.num_particles = len(t_file[0][0]) 
		self.size = self.file_num*self.traj_length*self.num_particles
	def __len__(self):
		
		return self.size

	def __getitem__(self,idx):
		#file_path = os.path.join(self.file_directory,self.file_names[idx])
		#file_to_use = np.load(file_path)
		#file_to_use = np.load(self.file_names[idx])
		#past,future = traj2transitionpair(file_to_use,lagtime=self.lagtime)
		"""
		file_to_use = np.load(self.file_names[self.file_index])
		
		if int(idx+self.lagtime) <=  self.traj_length:
			past = file_to_use[idx][self.particle_index]
			future = file_to_use[idx+self.lagtime][self.particle_index]
		else:
			# once weve reached the end
			# re initialize our particle index
			self.particle_index = int()
			self.file_index += 1
			continue
		#### now, select the next particle
		self.particle_index += 1
		#self.traj_index += 1 
		#past = file_to_use[0]
		#future = file_to_use[self.lagtime]
		"""
		
		return past, future

	def get_features(self,traj,lagtime):
		"""
		returns time-lagged features based on a given lagtime
		In the supplemental information he said 'pairs'
		this cant possibly mean only one pair per trajectory?
		I will try this
		"""
		#from numba import njit
		#@njit
		#def get_lag(traj_,lagtime_)):
		#	for frame in traj:
		#		for 
		past = []
		future = []
		"""
		for frame in len(traj):
			for t_lag_frame in range():
				for particle
					past.append(traj[][])
					future.append(traj[][])
		"""
		return
