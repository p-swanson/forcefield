# AD 2.17.2026 ICXC NIKA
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
3/2/2026 added RAM efficient whitening
... fixed some buggies
2/19/26 added torch or numpy functionality
2/18/26 added whitening
2/17/26 built
==========
TODOLOG:
build by-lag to conserve mem
"""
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

Contains a series of functions for calculating
statistical properties with memory efficient
usage.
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
    def __init__(self,directory:str="./",file_slice:list=None,want_device="nan",debug:bool=True):
        """
        :param directory: the dir containing the feature vectors. Assumed to be in *.npy format
        :param file_slice: indices if we want to slice each .npy file. i.e. you only want to use a certain number of particles.
        :param device: kind of pointless, torch.device you want to use: "cpu", "gpu", and "auto" which tests for gpu, else, uses cpu, or nan = ignore
        """
        # TODO: add print to debug file print(debug_msg,file=out.log)
        self.direct = directory # what do you think this means? do you want me to write everything down? im running out of spac
        self.files = glob.glob(self.direct) # glob it
        self.n_files = len(self.files)
        self.file_slice = file_slice # indices if we want to slice each .npy file.. like
          # like, maybe you only want to use a certain number of particles or sumtin
        self.debug = debug # this is uh,, if you want to print stuff
        self.debug_msg = "# [ IN MEM DATASET ]:"
        # set device to use, in case.. idk
        # put in try block, just in case
        try:
            if want_device == "auto":
                self.DEVICE = device("cuda" if cuda_is_available() else "cpu")
            else:
                self.DEVICE = device(want_device)
        except Exception as exc:
            self.DEVICE = "nan"
            #continue

        if self.DEVICE != "nan":
            set_default_device(self.DEVICE)

    def __str__(cls):
        for name in self.files:
            print(name)
        return

    def __len__(cls):
        return cls.n_files

    def build(cls,lag:int=1,batch_size:int=64,shuff:bool=False,whiten:bool=True,
              indices:list=[],use_torch:bool=True,debug=True):
        """
        build the dataset... duh
        ------------------------
        :param lag: if specified, this will build the time-lagged dataset using get_lag()
        :param batch_size: the uhh, batch size..
        :param shuff: whether or not to uh,, "shuff" the data
        :param whiten: whether you want to whiten the dataset
        :param use_torch: use pytorch tensors (true) or numpy ndarrays (false)
        :param debug: print debug messages for each step.. reccomended
        :param indicies: feature vec indices to slice, used for get_lag()
        """
        time_0 = time.time()
        if lag:
            past,future = cls.get_lag(lag=lag,index_slice=indices,debug=debug)
            if whiten:
                past,future = cls.whiten_time_lag_twin_data(from_numpy(past),
                                                            from_numpy(future),
                                                            use_torch=True,
                                                            debug=True)

                dataset = TensorDataset(past,future)
                del past,future
            else:
                dataset = TensorDataset(from_numpy(past),from_numpy(future))
                del past,future
            if debug:
                DATASET_TIME = time.time() - time_0
                print(cls.debug_msg,f"BUILT DATASET, TIME: {DATASET_TIME:0.3f}")
            return DataLoader(dataset=dataset,batch_size=batch_size,shuffle=shuff)
        else:
            # dude, make it yourself
            # TODO: if they (me) dont need to create lagged dataset
            return

    def get_lag(cls,lag:int=1,whiten:bool=True,index_slice:list=[],debug=None):
        """
	takes the globbed files from __init__
	and then chops them into time-lagged pairs
	---------------
	files are in .npy format and are of shape:
        frames x particles x features
        :param lag: lagtime (in frames) to use to split your data.. hopefully you remember your frame interval?
        :param whiten: whether or not to whiten the data...
        :param debug: whether or not to print out information, will use file if speficied, otherwise stdout
        TODO: ^ that lol
        :param index_slice: indices to slice our feature inputs (start,stop,step)
	"""
        if index_slice:
            start_ind,stop_ind,step_ind = index_slice
            test_file = np.load(cls.files[0])
            n_frames = len(test_file)
            n_particles,n_features = test_file[0][start_ind:stop_ind:step_ind].shape
        else:
            test_file = np.load(cls.files[0])
            n_frames,n_particles,n_features = test_file.shape
        if debug:
            print(f"{cls.debug_msg} FILES: NUM FRAMES:{n_frames}\tNUM PARTICLES:{n_particles}\tNUM FEATURES:{n_features}")
            if index_slice:
                print(f"{cls.debu_msg} USING INDICES:",*[start_ind,stop_ind,step_ind])
            #print(f"{cls.debug_msg} OUT FILES SHAPE: {t_z}\t{t_y}\t{t_z}")
        # now, we pre-allocate... this might uh, use too much RAM but IDK, also IDC
        time_out = np.empty(shape=(int(cls.n_files*n_frames*n_particles),n_features))
        time_tau_out = np.empty(shape=(int(cls.n_files*n_frames*n_particles),n_features))
        for ind,file_i in enumerate(cls.files):
            # for each file
            tmp = np.load(file_i) # should probably get rid of this as it takes time
            n_particles = len(tmp[0][start_ind:stop_ind:step_ind]) # n_particles must stay the same: TODO, change this
            # TODO: VECTORIZE,,, OR NUMBA IF IM LAZY
            # so far ~50s for ~10GB of dator
            #frame_count = int()
            for frame in range(len(tmp)-lag):
                #frame_count += 1 am i stupid
                #for particle in range(len(tmp[0])):
                for particle in range(n_particles):
                    time_out[frame+particle] = tmp[frame][particle]
                    time_tau_out[frame+particle] = tmp[frame+lag][particle]
            del tmp #idk
            if debug:
                print(f"{cls.debug_msg} FINISHED FILE",ind,"NAME",file_i)
        ## FINISHED
        if debug:
            print(f"{cls.debug_msg} FINISHED GET LAG")
            print(f"{cls.debug_msg} TIME t SHAPE: {time_out.shape}")
            print(f"{cls.debug_msg} TIME t+tau SHAPE {time_tau_out.shape}")

        return time_out, time_tau_out

    def whiten_time_lag_twin_data(cls,time_t,time_t_tau,shrink:bool=True,
                                  eps:float=1e-4,use_torch:bool=True,
                                  indices:list=[],debug=False):
        """SOURCE: copied and numpy'd from yunrui et al
        whiten time-lagged data. return the pairs whitened with
        their respective data.
        data is assumed to be a numpy ndarray processed from
        frames x particles x features
        and now in the form
        frames*particles x features
        -------------------------------
        :param time_t: data at time=0
        :param time_t_tau: data at time=time_0+tau
        :param shrink: perform RBLW shrinkage
        :param use_torch: use pytorch tensors (true) or numpy ndarrays (false)
        :param debug: print messages for each step
        :param indices: feature vec indices to slice. see get_lag()
        """
        whtd_debug = "# [ WHITEN LAG ]:"
        # get specs
        time_0 = time.time()
        tmp1,n_features = time_t.shape
        tmp2,n_features2 = time_t_tau.shape
        if not (tmp1 == tmp2) and (n_features==n_features2):
            print(whtd_debug,"DATA ARE NOT THE SAME SHAPE, HEADS UP")
        if not use_torch:
            # PROCEED
            time_t_mu, time_t_tau_mu = cls.np_get_mu(time_t,time_t_tau,debug=debug)
            c_00,c_tt = cls.np_get_cov(time_t,time_t_tau,debug=debug)
            # RID MEAN
            np.subtract(time_t,time_t_mu,out=time_t)
            np.subtract(time_t_tau,time_t_tau_mu,out=time_t_tau)
            # OKAY NOW SQRT
            c_00_sqrt_inv = cls.np_sqrt_root_matrix(c_00,eps,debug=debug)
            c_tt_sqrt_inv = cls.np_sqrt_root_matrix(c_tt,eps,debug=debug)
            DATASET_TIME = time.time() - time_0
            if debug:
                print(whtd_debug,f"(ALMOST) WHITENED DATASET, TIME: {DATASET_TIME:0.3f}")
            return time_t @ c_00_sqrt_inv, time_t_tau @ c_tt_sqrt_inv
        else:
            # PROCEED
            time_t_mu, time_t_tau_mu = cls.torch_get_mu(time_t,time_t_tau,debug=debug)
            print(whtd_debug,"FINISHED MU")
            c_00,c_tt = cls.torch_get_cov(time_t,time_t_tau,debug=debug)
            print(whtd_debug,"FINISHED COV")
            # RID MEAN
            #time_t.sub_(time_t_mu)
            #time_t_tau.sub_(time_t_tau_mu)
            """
            this is INCREDIBLY leaky on RAM
            time_t = torch.sub(time_t,time_t_mu)
            time_t_tau = torch.sub(time_t_tau,time_t_tau_mu)
            """
            print(whtd_debug,"SUBTRACTED MU")
            # OKAY NOW SQRT
            c_00_sqrt_inv = cls.torch_sqrt_root_matrix(c_00,eps,debug=debug)
            print(whtd_debug,"c_00 DONE")

            c_tt_sqrt_inv = cls.torch_sqrt_root_matrix(c_tt,eps,debug=debug)
            print(whtd_debug,"c_tt DONE")

            DATASET_TIME = time.time() - time_0
            # ONLY ONE THAT WORKS!!
            stage = "STARTING.."
            try:
                stage = "GETTING TIME t"
                for ind in range(len(time_t)):
                    time_t[ind] = c_00_sqrt_inv @ (time_t[ind] - time_t_mu)
                print(whtd_debug,"FINISHED TIME t")
                stage = "GETTING TIME t+\\tau"
                for ind in range(len(time_t)):
                    time_t[ind] = c_tt_sqrt_inv @ (time_t_tau[ind] - time_t_tau_mu)
                print(whtd_debug,"FINISHED TIME t + \\tau")
           ######
                print(whtd_debug,"SUBTRACTED MU")
            except Exception as exc:
                print(whtd_debug,f"FAILED AT {stage}... YOU PROBABLY WENT OVER ON RAM....")

            if debug:
                print(whtd_debug,f"(ALMOST) WHITENED DATASET, TIME: {DATASET_TIME:0.3f}")
            return time_t.mm(c_00_sqrt_inv), time_t_tau.mm(c_tt_sqrt_inv)

                 #======================================#
                 #            TORCH VERSIONS            #
                 #======================================#

    def torch_get_mu(cls,time_t,time_t_tau,shrink:bool=True,debug=False):
        ################### get MU ###################
        tgmu_debug = "# [ TORCH GET MU]:"
        time_0 = time.time()
        # allocate mr.
        tmp1,n_features = time_t.shape
        tmp2,n_features2 = time_t_tau.shape
        if not (tmp1 == tmp2) and (n_features==n_features2):
            print(tgmu_debug,"DATA ARE NOT THE SAME SHAPE, HEADS UP")
        time_t_mu = torch.zeros(n_features)
        time_t_tau_mu = torch.zeros(n_features2)
        N = int()
        for time_t_data, time_t_tau_data in zip(time_t,time_t_tau):
            time_t_mu.add_(time_t_data)#,out=time_t_mu)
            time_t_tau_mu.add_(time_t_tau_data)#,out=time_t_tau_mu)
            N += 1
        time_t_mu.div_(N)#out=time_t_mu)
        time_t_tau_mu.div_(N)#,out=time_t_tau_mu)
        MU_TIME = time.time() - time_0
        if debug:
            print(tgmu_debug,"MU COMPLETE")
            print(tgmu_debug,"PAST MU SHAPE:",time_t_mu.shape,"FUTURE MU SHAPE:",time_t_tau_mu.shape)
            print(tgmu_debug,f"TIME TO COMPLETE: {MU_TIME:0.3f}")

        return time_t_mu, time_t_tau_mu

    def torch_get_cov(cls,time_t,time_t_tau,shrink:bool=True,debug=False):
        ################### get cov ###################
        tgcov_debug = "# [ TORCH GET COV ]:"
        # get specs
        time_0 = time.time()
        tmp1,n_features = time_t.shape
        tmp2,n_features2 = time_t_tau.shape
        if not (tmp1 == tmp2) and (n_features==n_features2):
            print(tgcov_debug,"DATA ARE NOT THE SAME SHAPE, HEADS UP")
        time_t_cov = torch.zeros(n_features,n_features)
        time_t_tau_cov = torch.zeros(n_features,n_features)
        # start, yes
        N = int()
        for time_t_data, time_t_tau_data in zip(time_t,time_t_tau):
            time_t_cov.add_(torch.matmul(time_t_data.T,time_t_data))
            time_t_tau_cov.add_(torch.matmul(time_t_tau_data.T,time_t_tau_data))
            N +=1
        time_t_cov.div_(N)
        time_t_tau_cov.div_(N)
        if shrink:
            time_t_cov,_ = cls.torch_rao_blackwell_ledoit_wolf(covmatrix=time_t_cov,num_data=len(time_t))
            time_t_tau_cov, _ = cls.torch_rao_blackwell_ledoit_wolf(covmatrix=time_t_tau_cov,num_data=len(time_t_tau))
        COV_TIME = time.time() - time_0
        if debug:
            print(tgcov_debug,"COV COMPLETED")
            print(tgcov_debug,"FUTURE COV SHAPE:",time_t_cov.shape,"PAST COV SHAPE:",time_t_tau_cov.shape)
            print(tgcov_debug,f"COV TIME: {COV_TIME:0.3f}")

        return time_t_cov, time_t_tau_cov

    def torch_rao_blackwell_ledoit_wolf(cls,covmatrix,num_data:int,debug=False):
        """ SOURCE: yunrui et al.
        Rao-Blackwellized Ledoit-Wolf shrinkaged estimator of the covariance matrix.
        [1] Chen, Yilun, Ami Wiesel, and Alfred O. Hero III. "Shrinkage
        estimation of high dimensional covariance matrices" ICASSP (2009)

        Parameters
        ----------
        :param covmatrix: The covariance matrix used to perform the shrinkage estimation.
        :param num_data:  The number of  data used to compute the covariance matrix
        """
        tshrink_debug = "# [ TORCH RBLW ]:"
        matrix_dim = covmatrix.shape[0]
        assert covmatrix.shape == (matrix_dim, matrix_dim), f"{tshrink_debug} COV MATRIX NOT SQUARE!! SHAPE:{covmatrix.shape}"
        ###
        alpha = (num_data-2)/(num_data*(num_data+2))
        beta = ((matrix_dim+1)*num_data - 2) / (num_data*(num_data+2))

        trace_covmatrix_squared = torch.sum(covmatrix*covmatrix)
        U = ((matrix_dim * trace_covmatrix_squared / torch.trace(covmatrix)**2) - 1)
        rho = min(alpha + beta/U, 1)

        F = (torch.trace(covmatrix) / matrix_dim) * torch.eye(matrix_dim)
        return (1-rho)*covmatrix + rho*F, rho

    def torch_sqrt_root_matrix(cls,matrix,eps=1e-6,debug=False):
        """SOURCE: taken from yunrui et al.
        Calculate the sqrt root of the given matrix
        Parameters
        ----------
        matrix: torch.Tensor, default=None
        The input matrix to be calculated
        eps: float, default:1e-6
        The epsilon coefficient to ensure numerical stabilities
        Returns
        ----------
        _sqrt_matrix: torch.Tensor
        """
        tsqrt_debug = "# [ TORCH SQRT ]:"
        # get specs
        tmp1,n_features = time_t.shape
        tmp2,n_features2 = time_t_tau.shape
        if not (tmp1 == tmp2) and (n_features==n_features2):
            print(tsqrt_debug,"DATA ARE NOT THE SAME SHAPE, HEADS UP")

        eigenval, eigenvec = torch.linalg.eigh(matrix) # since cov
        _diag = torch.diag(1 / torch.sqrt(torch.abs(eigenval) + eps))
        _sqrt_matrix = torch.matmul(torch.matmul(eigenvec, _diag), eigenvec.T)

        return _sqrt_matrix


                 #======================================#
                 #            NUMPY VERSIONS            #
                 #======================================#


    def np_get_mu(cls,time_t,time_t_tau,shrink:bool=True,debug=False):
        ################### get MU ###################
        time_0 = time.time()
        # allocate mr.
        tmp1,n_features = time_t.shape
        tmp2,n_features2 = time_t_tau.shape
        if not (tmp1 == tmp2) and (n_features==n_features2):
            print(cls.debug_msg,"DATA ARE NOT THE SAME SHAPE, HEADS UP")
        time_t_mu = np.zeros(shape=n_features)
        time_t_tau_mu = np.zeros(shape=n_features2)
        N = int()
        for time_t_data, time_t_tau_data in zip(time_t,time_t_tau):
            np.add(time_t_mu,time_t_data,out=time_t_mu)
            np.add(time_t_tau_mu,time_t_tau_data,out=time_t_tau_mu)
            N += 1
        np.divide(time_t_mu,N,out=time_t_mu)
        np.divide(time_t_tau_mu,N,out=time_t_tau_mu)
        MU_TIME = time.time() - time_0
        if debug:
            print(cls.debug_msg,"MU COMPLETE")
            print(cls.debug_msg,"PAST MU SHAPE:",time_t_mu.shape,"FUTURE MU SHAPE:",time_t_tau_mu.shape)
            print(cls.debug_msg,f"TIME TO COMPLETE: {MU_TIME:0.3f}")

        return time_t_mu, time_t_tau_mu

    def np_get_cov(cls,time_t,time_t_tau,shrink:bool=True,debug=False):
        ################### get cov ###################
         # get specs
        time_0 = time.time()
        tmp1,n_features = time_t.shape
        tmp2,n_features2 = time_t_tau.shape
        if not (tmp1 == tmp2) and (n_features==n_features2):
            print(cls.debug_msg,"DATA ARE NOT THE SAME SHAPE, HEADS UP")
        time_t_cov = np.zeros(shape=(n_features,n_features))
        time_t_tau_cov = np.zeros(shape=(n_features,n_features))
        # start, yes
        N = int()
        for time_t_data, time_t_tau_data in zip(time_t,time_t_tau):
            np.add(time_t_cov,np.matmul(time_t_data.T,time_t_data),out=time_t_cov)
            np.add(time_t_tau_cov,np.matmul(time_t_tau_data.T,time_t_tau_data),out=time_t_tau_cov)
            N +=1
        np.divide(time_t_cov,N,out=time_t_cov)
        np.divide(time_t_tau_cov,N,out=time_t_tau_cov)
        if shrink:
            time_t_cov,_ = cls.rao_blackwell_ledoit_wolf(covmatrix=time_t_cov,num_data=len(time_t))
            time_t_tau_cov, _ = cls.rao_blackwell_ledoit_wolf(covmatrix=time_t_tau_cov,num_data=len(time_t_tau))
        COV_TIME = time.time() - time_0
        if debug:
            print(cls.debug_msg,"COV COMPLETED")
            print(cls.debug_msg,"FUTURE COV SHAPE:",time_t_cov.shape,"PAST COV SHAPE:",time_t_tau_cov.shape)
            print(cls.debug_msg,f"COV TIME: {COV_TIME:0.3f}")

        return time_t_cov, time_t_tau_cov

    def np_sqrt_root_matrix(cls,matrix,eps=1e-6,debug=False):
        """SOURCE: taken from yunrui et al.
        Calculate the sqrt root of the given matrix
        Parameters
        ----------
        matrix: torch.Tensor, default=None
        The input matrix to be calculated
        eps: float, default:1e-6
        The epsilon coefficient to ensure numerical stabilities
        Returns
        ----------
        _sqrt_matrix: torch.Tensor
        """
        # get specs
        tmp1,n_features = time_t.shape
        tmp2,n_features2 = time_t_tau.shape
        if not (tmp1 == tmp2) and (n_features==n_features2):
            print(cls.debug_msg,"DATA ARE NOT THE SAME SHAPE, HEADS UP")

        eigenval, eigenvec = np.linalg.eigh(matrix) # since cov
        _diag = np.diag(1 / np.sqrt(np.abs(eigenval) + eps))
        _sqrt_matrix = np.matmul(np.matmul(eigenvec, _diag), eigenvec.T)

        return _sqrt_matrix


    def np_rao_blackwell_ledoit_wolf(cls,covmatrix,num_data:int,debug=False):
        """ SOURCE: yunrui et al.
        Rao-Blackwellized Ledoit-Wolf shrinkaged estimator of the covariance matrix.
        [1] Chen, Yilun, Ami Wiesel, and Alfred O. Hero III. "Shrinkage
        estimation of high dimensional covariance matrices" ICASSP (2009)

        Parameters
        ----------
        :param covmatrix: The covariance matrix used to perform the shrinkage estimation.
        :param num_data:  The number of  data used to compute the covariance matrix
        """
        matrix_dim = covmatrix.shape[0]
        assert covmatrix.shape == (matrix_dim, matrix_dim), f"{cls.debug_msg} COV MATRIX NOT SQUARE!! SHAPE:{covmatrix.shape}"
        ###
        alpha = (num_data-2)/(num_data*(num_data+2))
        beta = ((matrix_dim+1)*num_data - 2) / (num_data*(num_data+2))

        trace_covmatrix_squared = np.sum(covmatrix*covmatrix)
        U = ((matrix_dim * trace_covmatrix_squared / np.trace(covmatrix)**2) - 1)
        rho = min(alpha + beta/U, 1)

        F = (np.trace(covmatrix) / matrix_dim) * np.eye(matrix_dim)
        return (1-rho)*covmatrix + rho*F, rho
