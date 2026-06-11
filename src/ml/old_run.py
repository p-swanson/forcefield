import numpy
import torch
from torch.utils.data import Dataset
from tae import *
from custom_dataset import *
#####
t_data = custom_dataset(file_directory="../../KA/training_data/")
dataset = Dataloader(t_data)
##
mod = time_lagged_autoencoder(input_dim=200)
err = mod.fit(dataset)
to_test = np.load("features_KA_t0.5_round_10.npy")
to_fit = torch.from_numpy(to_test[0][:3277])
out = mod.transform(to_fit)
##
with open("test_run.txt","w+") as rr:
	for data in out:
		rr.write(f"{data[0]:0.3f}\t{data[1]:0.3f}\n")
with open("test_run_err.txt","w+") as rr:
	for data in err:
		rr.write(f"{data:0.3f}\n")


