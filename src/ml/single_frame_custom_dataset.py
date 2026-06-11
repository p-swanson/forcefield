import pandas as pd
import os
import torch
from torch.utils.data import Dataset
import numpy as np
import glob
from utils import *
# AD 12/4/2025
#
# VERSION USE SINGLE NPY 
# use double-counted feature vectors
# with length 4096 1 frame
# each "round" i.e. random ensemble
# is stored in a parent directory
# with each round having a child 
# directory named round_X/
# where the frames 0-20 are stored
# in lagtimes of 0.1tau

#############################
#	VERSION: Mk.I.beta		#
#############################
# STABLE: ?
# WORKS: ?
# 11/19/2025: per FRAME, rather than per particle
# 11/13/2025: added batch=False, shuffle = True, print rando
# 10/23/2025: idk, i forgor
#===========================#
class custom_dataset(Dataset):
	"""
	IGNORE:::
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
		#self.file_names = glob.glob(f"{self.file_directory}*npy")#[:10]
		#self.file_num = len(self.file_names)
		self.total_num_dir = len(glob.glob(f"{self.file_directory}*"))
		#t_file = np.load(self.file_names[0])# to get size
		# this is a bad way of doing this but
		# I want to load a file, then iterate through the pairs
		self.file_num = 20  # files in each dir
		self.particle_index = int()
		# same
		#self.traj_length = 3277 #len(t_file)
		self.use_new_traj = True
		self.file_index = int()
		self.traj_index = int()
		self.num_particles = 3277 #len(t_file[0][:3277])
		self.size = int(self.total_num_dir*(self.file_num-1)*self.num_particles)
		# self.dir_and_files = os.walk(self.file_directory) 
		# this will make an 
		#iterator of our filetree
		# _ = next(self.dir_and_files)
		# = self.file_num*self.num_particles*int(self.traj_length-self.lagtime)
        	#self.use_new_traj = True
        	#del t_file
		self.use_new_dir = True
		self.rando_ = np.random.randint(0,self.size)
		self.epoch_ = int()
		self.use_new_dir = False
	def __len__(self):
		#return self.size
		"""return single pair per traj"""
		return self.size

	def __getitem__(self,idx):
		#print("using particle",self.particle_index)
		# there has to be a better way to do this
		if idx == 0:
			# keep track of epochs
			self.epoch_ += 1
			#self.frame_count = int()
			self.file_index = 0
			#self.p = 0 #idx%self.traj_length
			#self.f = self.p+self.lagtime
			self.particle_index = int()
			self.use_new_traj = True
			self.use_new_dir = True
			self._round = int(1)
			self.traj_index = int()
			# get the dirs in the parent dir
			self.dir_and_files = os.walk(self.file_directory)
			# this will make an 
			#iterator of our filetree
			_ = next(self.dir_and_files) # init
			#self.file_prefix ,_,self.files_in_dir = next(self.dir_and_files)
			# now sort the files according to their frame
			#self.sorted_files_in_child_dir = sorted(self.files_in_dir,key=lambda w: w.split("_")[-1].split(".")[0])
		
		if self.use_new_dir:
			#print("EPOCH:",self.epoch_,"using file",self.file_index,"index",idx,"starting at PI:",self.particle_index)
			#self.file_to_use = np.load(self.file_names[self.file_index])
			#print(self.file_to_use)
			#print("using ensemble")
			self.frame_count = int()
			self.particle_index = int()
			self.traj_index = int()
			##
			self.use_new_traj = True
			self.file_prefix,_,self.files_in_dir = next(self.dir_and_files)
			self.to_use_files = sorted(self.files_in_dir,key=lambda w: w.split("_")[-1].split(".")[0])
			self.use_new_dir = False
			# need to make .. iterative
			#print("USING ENSEMBLE:",self.file_prefix)
			#self.file_to_use = np.load(self.to_use_files)
		#self.file_to_use[frame][partle haha]
		if self.use_new_traj:
			# load the .npy files
			# at t and t+lag
			self.past_file_to_use = np.load(f"{self.file_prefix}/{self.to_use_files[self.traj_index]}")
			self.future_file_to_use = np.load(f"{self.file_prefix}/{self.to_use_files[self.traj_index+self.lagtime]}")
			self.use_new_traj = False
			self.particle_index = int(0)
		################################
		# then, read individual particles
		past = self.past_file_to_use[self.particle_index]
		future = self.future_file_to_use[self.particle_index]
		self.particle_index += 1	
		####	PRINT OUT RANDOM VECOTR TO CHECK	###
		if idx == self.rando_:
			with open("random_vector.txt","w+") as poo:
				poo.write("# random vector spit out in the training process\n")
				poo.write("# it uh, should look good.\n")
				for line in past:
					poo.write(f"{line:0.3f}\n")
		#####################################################
		if self.particle_index == self.num_particles:
			# if we reach the end of the frame 
			# then, go to the next time-lag pair
			#self.p += 1  #idx%self.traj_length
			#self.f = self.p+self.lagtime
			self.traj_index += 1 
			# DEBUG print(f"# USED particle ID: {self.particle_index-1}")
			self.particle_index = int()
			#
			# DEBUG print(f"# USED TRAJ INDEX: {self.traj_index-1}")
			#self.frame_count += 1
			# DEBUG print(f"# THIS WAS FILE AT TIME T: {self.file_prefix}/{self.to_use_files[self.traj_index-1]}")
			# DEBUG print(f"# THIS WAS FILE AT TIME T+TAU: {self.file_prefix}/{self.to_use_files[self.traj_index-1+self.lagtime]}")
			self.use_new_traj = True
			# BUT.. if the lagtime reaches the end of the files in the directory
			if self.traj_index >= (self.file_num-self.lagtime):
				# then move to a new file
				self.use_new_traj = True
				self.use_new_dir = True
				#print(f"particle ID: {self.particle_index}")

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
