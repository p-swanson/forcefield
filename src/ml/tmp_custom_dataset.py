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
		self.size = int((self.file_num-1)*self.num_particles)
		# self.dir_and_files = os.walk(self.file_directory) 
		# this will make an 
		#iterator of our filetree
		# _ = next(self.dir_and_files)
		# = self.file_num*self.num_particles*int(self.traj_length-self.lagtime)
        	#self.use_new_traj = True
        	#del t_file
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
			self.frame_count = int()
			self.file_index = 0
			self.p = 0 #idx%self.traj_length
			self.f = self.p+self.lagtime
			self.particle_index = int()
			self.use_new_traj = True
			self._round = int(1)
			# get the dirs in the parent dir
			self.dir_and_files = os.walk(self.file_directory) 
                	# this will make an 
                	# iterator of our filetree
                	 _ = next(self.dir_and_files) # init
			self.file_prefix ,_,self.files_in_dir = next(self.dir_and_files)
			# now sort the files according to their frame
			self.sorted_files_in_child_dir = sorted(self.files_in_dir,key=lambda w: w.split("_")[-1].split(".")[0])
		
		##### TMP
		if something:
			past = np.load(self.sorted_files_in_child_dir[self.file_ind-1])
			future = np.load(self.sorted_files_in_child_dir[self.file_ind])
			
		# if we reach the end of the files in the child dir
		if self.file_ind == len(self.sorted_files_in_child_dir)-1:
			# then move to a new (next) dir
			self.use_new_traj = True
		
		if self.use_new_traj:
			print("EPOCH:",self.epoch_,"using file",self.file_index,"index",idx,"starting at PI:",self.particle_index)
			#self.file_to_use = np.load(self.file_names[self.file_index])
			#print(self.file_to_use)
			self.frame_count = int()
			self.particle_index = int()
			##
			self.use_new_traj = False
			self.file_prefix,_,self.files_in_dir = next(self.dir_and_files)
			self.to_use_files = sorted(self.files_in_dir,key=lambda w: w.split("_")[-1].split(".")[0])
		# need to make .. iterative
		self.file_to_use = np.load(self.to_use_files)
		#self.file_to_use[frame][partle haha]
		past = self.file_to_use[self.p][self.particle_index]
		future = self.file_to_use[self.f][self.particle_index]
		self.particle_index += 1# idx%self.num_particles
		if idx == self.rando_:
			with open("random_vector.txt","w+") as poo:
				poo.write("# random vector spit out in the training process\n")
				poo.write("# it uh, should look good.\n")
				for line in past:
					poo.write(f"{line:0.3f}\n")

		if self.particle_index-1 == self.num_particles:
			# at the end of the particle list
			# restart and then use a new lag
			#self.p += 1  #idx%self.traj_length
			#self.f = self.p+self.lagtime
			self.file_ind += 1 
			self.particle_index = int()
			self.frame_count += 1

			#print(f"EOparticle reached at {self.particle_index}, lagtime = {self.f-self.p} and using frames: {self.p} and lagframe: {self.f}")
			# BUT.. if the lagtime reaches the end of the file
			if self.frame_count >= (self.traj_length)-self.lagtime:
				# then move to a new file
				self.use_new_traj = True
				self.file_index += 1
				print(f"frames:\ntime_lag: {self.p}\ntime: {self.f}\n")
				print(f"particle ID: {self.particle_index}")
				# reset our lagtimes
				self.p = 0  #idx%self.traj_length
				self.f = self.p+self.lagtime


		return past, future


