import pandas as pd
import os
import torch
from torch.utils.data import Dataset
import numpy as np
import glob
from utils import *
#############################
#	VERSION: Mk.I.beta		#
#############################
# STABLE: ?
# WORKS: ?
# 10/23/2025
#===========================#
class custom_dataset(Dataset):
	"""
	Dataset for pre-crafted feature vectors
	--- parameters ---
	file_directory: path/to/directory where data is located
	lagtime: lagtime (in frames) to use when fetching the
	feature vectors. this depends on how you saved the feature vectors
	so maybe think ahead okay you moron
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
		self.file_names = glob.glob(f"{self.file_directory}*npy")#[:10]
		self.file_num = len(self.file_names)
		t_file = np.load(self.file_names[0])# to get size
		# this is a bad way of doing this but
		# I want to load a file, then iterate through the pairs
		self.particle_index = int()
		# same
		self.traj_length = len(t_file)
		self.use_new_traj = True
		self.file_index = int()
		self.traj_index = int()
		self.num_particles = len(t_file[0][:3277])
		self.size = self.file_num*self.num_particles*int(self.traj_length-self.lagtime)
		print(f"# [ CUSTOM DATALOADER ]: TRAJ LENGTH: {self.traj_length}, NUM PARTICLES: {self.num_particles}, TOTAL SIZE: {self.size}")
	#self.use_new_traj = True
        #del t_file

	def __len__(self):
		#return self.size
		"""return single pair per traj"""
		return self.size

	def __getitem__(self,idx):
		#print("using particle",self.particle_index)
		# there has to be a better way to do this
		if idx == 0:
			# keep track of epochs
			self.frame_count = int()
			self.file_index = 0
			self.p = 0 #idx%self.traj_length
			self.f = self.p+self.lagtime
			self.particle_index = int()
			self.use_new_traj = True
			print(f"# [ CUSTOM DATALOADER]: INDEX SET AT ZERO")
		if self.use_new_traj:
			print("# [ CUSTOM DATALOADER ]: USING FILE:",self.file_names[self.file_index],"FID:",self.file_index,"INDEX:",idx,"STARTING AT PI:",self.particle_index)
			self.file_to_use = np.load(self.file_names[self.file_index])
			#print(self.file_to_use)
			self.frame_count = int()
			self.particle_index = int()
			##
			self.use_new_traj = False

		# need to make .. iterative
		#self.file_to_use[frame][partle haha]
		past = self.file_to_use[self.p][self.particle_index]
		future = self.file_to_use[self.f][self.particle_index]
		self.particle_index += 1# idx%self.num_particles
		####
		if self.particle_index-1 == self.num_particles:
			# at the end of the particle list
			# restart and then use a new lag
			self.p += 1  #idx%self.traj_length
			self.f = self.p+self.lagtime
			self.particle_index = int()
			self.frame_count += 1

			#print(f"EOparticle reached at {self.particle_index}, lagtime = {self.f-self.p} and using frames: {self.p} and lagframe: {self.f}")
			# BUT.. if the lagtime reaches the end of the file
			if self.frame_count >= (self.traj_length)-self.lagtime:
				# then move to a new file
				self.use_new_traj = True
				self.file_index += 1
				#print(f"frames:\ntime_lag: {self.p}\ntime: {self.f}\n")
				#print(f"particle ID: {self.particle_index}\n")
				print(f"# [ CUSTOM DATALOADER ]: REACHED EOF")
				print(f"# [ CUSTOM DATALOADER ]: PARTICLE INDEX: {self.particle_index}, TIME {self.p}, TIME+TAU {self.f}")
				# reset our lagtimes
				self.p = 0  #idx%self.traj_length
				self.f = self.p+self.lagtime


		return past, future


		"""
		OLD
		def __getitem__(self,idx):
			# there has to be a better way to do this
			if idx == 0:
				# keep track of epochs
				self.file_index = 0
			if self.use_new_traj:
				#print("using",self.file_index,"index",idx)
				self.file_to_use = np.load(self.file_names[self.file_index])
				#print(self.file_to_use)
				self.use_new_traj = False
			# need to make .. iterative
			past = self.file_to_use[0][idx%self.num_particles]
			future = self.file_to_use[self.lagtime][idx%self.num_particles]

			if (idx//self.num_particles > 0) and (idx%self.num_particles == 0):
				self.use_new_traj = True
				self.file_index += 1
			"""
