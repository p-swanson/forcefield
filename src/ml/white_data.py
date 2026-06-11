# AD 2/17/26 ICXC NIKA
import numpy as np
import random
import os
import torch
import glob
#from utils import  _calculate_mean, covariance, sqrt_root_matrix, whiten_data
"""
this function whitens feture input data
"""

def get_lag_from_traj(direc:str="./",lag:int=1,debug=None):
    """
    get lagtime twins from trajectory of feature vectors
    assumed to be in .npy format and of shape: frames x particles x features
    
    takes the globbed files from dir, 
    and then chops them into time-lagged pairs
    ---------------

    :param direc: directory of feature vectors,,,files are in .npy format and are of shape: frames x particles x features
    :param lag: lagtime (in frames) to use to split your data.. hopefully you remember your frame interval?
    :param debug: whether or not to print out information, will use file if speficied, otherwise stdout
    TODO: ^ that lol
    """
    debug_msg = "# [ GET LAG ]:"

    files = glob.glob(direc)
    test_file = np.load(files[0])
    n_frames,n_particles,n_features = test_file.shape
    ### to test at end
    to_test1 = test_file[0][0] # first particle first time
    to_test1lag = test_file[lag][0] # first particle, time + \tau
    to_test2 = test_file[2][3] # fourth particle, second time
    to_test2lag = test_file[3][3] # fourth particle, second time + \tau
    ####
    del test_file # to save space
    
    if debug:
        print(f"{debug_msg} FILES:{len(files)}\tNUM FRAMES:{n_frames}\tNUM PARTICLES:{n_particles}\tNUM FEATURES:{n_features}")
        #print(f"{cls.debug_msg} OUT FILES SHAPE: {t_z}\t{t_y}\t{t_z}")
        # now, we pre-allocate... this might uh, use too much RAM but IDK, also IDC
    time_out = np.empty(shape=(int(n_files*n_frames*n_particles),n_features))
    time_tau_out = np.empty(shape=(int(n_files*n_frames*n_particles),n_features))
    for ind,file_i in enumerate(files):
        # for each file
        tmp = np.load(file_i)
        # TODO: VECTORIZE,,, OR NUMBA IF IM LAZY so far ~50s for ~10GB of dator
        #frame_count = int()
        for frame in range(len(tmp)-lag):
            #frame_count += 1 am i stupid
            for particle in range(len(tmp[0])):
                time_out[frame+particle] = tmp[frame][particle]
                time_tau_out[frame+particle] = tmp[frame+lag][particle]
        if debug:
            print(f"{cls.debug_msg} FINISHED FILE",ind,"NAME",file_i)
        ## FINISHED
    ## testing
    if not np.all(to_test1==time_out[0]) and np.all(to_test1lag==time_tau_out[0]):
        msg = " TRANSFORMED TRAJS DO NOT MATCH"
        print(f"{debug_msg}{msg}.. idek how this would happen, i only checked the first file though...")
    return time_out, time_tau_out


"""
        #sep_ = 10*"="
        #print(sep_)
        print("# [ TAE ]: GETTING MEAN")
        #print(sep_)
        self._past_mean, self._future_mean = _calculate_mean(dataloader=train_loader)
        print(f"# [ TAE ]: PAST MU SHAPE {self._past_mean.shape} FUTURE MU SHAPE {self._future_mean.shape}")
        print("# [ TAE ]: GETTING COVARIANCE")
        #print(sep_)
        self._c00, self._c0t, self.ctt = covariance(dataloader=train_loader, remove_mean=True, shrinkage=shrinkage)
        self._sqrt_c00 = sqrt_root_matrix(matrix=self._c00, eps=eps); self._sqrt_ctt = sqrt_root_matrix(matrix=self.ctt, eps=eps)
        print(f"# [ TAE ]: C_00 SHAPE {self._c00}, C_0t {self._c0t.shape}, C_tt {self.ctt.shape}")
        print("# [ TAE ]: GETTING COVARIANCE")
        #print(sep_)
        _past_data, _future_data = next(iter(train_loader))
        print("# [ TAE ]: PAST DATA SHAPE: {_past_data.shape}, FUTURE DATA SHAPE: {_future_data.shape}")
        print("# [ TAE ]: SUBTRACTING MU AND WHITENING")
        _past_data -= self._past_mean; _future_data -= self._future_mean
        _past_data = _past_data.mm(self._sqrt_c00); _future_data = _future_data.mm(self._sqrt_ctt)
        print("# [ TAE ]: PAST DATA SHAPE: {_past_data.shape}, FUTURE DATA SHAPE: {_future_data.shape}")
        print("# [ TAE ]: CREATING TRAINLOADER")
        #print(sep_)
        whiten_traindata = torch.utils.data.TensorDataset(_past_data, _future_data)
        whiten_trainloader = torch.utils.data.DataLoader(dataset=whiten_traindata, batch_size=train_loader.batch_size, shuffle=False, num_workers=1)
        print("# [ TAE ]: COMPLETED WHITENING, STARTING TRAINING")
        #print(sep_)
        #print(sep_)
        if  validation_loader != None:
            _past_validation, _future_validation = next(iter(validation_loader))
            _past_validation -= self._past_mean; _future_validation -= self._future_mean
            _past_validation = _past_validation.mm(self._sqrt_c00); _future_validation = _future_validation.mm(self._sqrt_ctt)
            
            whiten_validatedata = torch.utils.data.TensorDataset(_past_validation, _future_validation)
            whiten_validateloader = torch.utils.data.DataLoader(dataset=whiten_validatedata, batch_size=validation_loader.batch_size, shuffle=False, num_workers=1)
import numpy as np
import torch
from torch.utils.data import Dataset, TensorDataset, DataLoader
from tqdm import tqdm, trange
"""
def traj2transitionpair(traj, lagtime=50):
    """
    Transform the time-sequence trajectory into the transition pairs with given lagtime

    Parameters
    ----------
    traj: list-like, shape: (num_trajs, )(length_traj, num_features)
        The ensemble of trajectories used to create time lagged dataset.
    lagtime: int, default=None
        The lag time to construct the transition pairs, default unit is the frame
    ----------

    """
    try:
        len(traj.shape) == 3
    except:
        ValueError("The input data should have 3 dimensions;")
    
    _pastdata = []
    _futuredata = []
    for i in range(len(traj)):
        for j in range(len(traj[i])-lagtime):
            _pastdata.append(traj[i][j])
            _futuredata.append(traj[i][j+lagtime])
    return torch.from_numpy(np.array(_pastdata)), torch.from_numpy(np.array(_futuredata))


def _calculate_mean(dataloader):
    
    """
    Calculate the mean value of different features of the data; the past and future are calculated seperately

    Parameters
    ----------
    dataloader: TensorDataset
        The input dataloader containing past-future transition pairs to calculate the mean value
    ----------

    """
    # okay, uh this is pointless, 
    # doing None.add_ will ALWAYS result in an Attribute error
    # so uh,, instead of allocating,,, he triggers an error??
    # TODO: FIX THIS!!!
    pastmean, futuremean = None, None
    for _pastdata, _futuredata in dataloader:
        try:
            pastmean.add_(_pastdata.sum(dim=0))
        except AttributeError:
            pastmean = _pastdata.sum(dim=0)
        try:
            futuremean.add_(_futuredata.sum(dim=0))
        except AttributeError:
            futuremean = _futuredata.sum(dim=0)
    pastmean.div_(float(len(dataloader.dataset)))
    futuremean.div_(float(len(dataloader.dataset)))
    return pastmean, futuremean


def rao_blackwell_ledoit_wolf(covmatrix=None, num_data=None):
    """
    Rao-Blackwellized Ledoit-Wolf shrinkaged estimator of the covariance matrix.
    [1] Chen, Yilun, Ami Wiesel, and Alfred O. Hero III. "Shrinkage
    estimation of high dimensional covariance matrices" ICASSP (2009)

    Parameters
    ----------
    covmatrix: torch.Tensor, default=None
        The covariance matrix used to perform the Rao-Blackwellized Ledoit-Wolf shrinkaged estimation.
    num_data: int, default=None
        The number of the data used to compute the covariance matrix.
    
    ----------

    """
    matrix_dim = covmatrix.shape[0]
    assert covmatrix.shape == (matrix_dim, matrix_dim), "The input covariance matrix does not have the squared shape;"

    alpha = (num_data-2)/(num_data*(num_data+2))
    beta = ((matrix_dim+1)*num_data - 2) / (num_data*(num_data+2))

    trace_covmatrix_squared = torch.sum(covmatrix*covmatrix)  
    U = ((matrix_dim * trace_covmatrix_squared / torch.trace(covmatrix)**2) - 1)
    rho = min(alpha + beta/U, 1)

    F = (torch.trace(covmatrix) / matrix_dim) * torch.eye(matrix_dim).to(device=covmatrix.device)
    return (1-rho)*covmatrix + rho*F, rho


def covariance(dataloader, remove_mean=True, shrinkage=False):
    
    """
    Calculation of self, instantaneous, time-lagged correlation matrix. C_{00}, c_{0t}, c_{tt}

    Parameters
    ----------
    dataloader: TensorDataset
        The input dataloader containing past-future transition pairs to calculate the mean value
    remove_mean: bool, default:True
        The bool value used to decide if to remove the mean values for both the pastdata and futuredata.
    shrinkage: bool, default:True
        The bool value used to decide if the rao_blackwell_ledoit_wolf esimation method is used for covariance matrix calculation.
    Returns
    ----------
    pastcovmat: torch.Tensor, shape: (num_features, num_features) 
        Self-instantaneous correlation matrix generated from pastdata.
    overlapcovmat: torch.Tensor, shape: (num_features, num_features)
        Time lagged correlation matrix generated from pastdata.
    futurecovmat: torch.Tensor, shape: (num_features, num_features)
        Self-instantaneous correlation matrix generated from futuredata. 
    """

    pastmean, futuremean = _calculate_mean(dataloader=dataloader)
    pastcovmat, overlapcovmat, futurecovmat = None, None, None
    # TODO: FIX THIS 
    for _pastdata, _futuredata in dataloader:
        if remove_mean:
            _pastdata.sub_(pastmean[None, :]); _futuredata.sub_(futuremean[None, :])
        try:
            pastcovmat.add_(torch.matmul(_pastdata.T, _pastdata))
        except AttributeError:
            pastcovmat = torch.matmul(_pastdata.T, _pastdata)
        try:
            overlapcovmat.add_(torch.matmul(_pastdata.T, _futuredata))
        except AttributeError:
            overlapcovmat = torch.matmul(_pastdata.T, _futuredata)
        try:
            futurecovmat.add_(torch.matmul(_futuredata.T, _futuredata))
        except AttributeError:
            futurecovmat = torch.matmul(_futuredata.T, _futuredata)
    pastcovmat.div_(float(len(dataloader.dataset)))
    overlapcovmat.div_(float(len(dataloader.dataset)))
    futurecovmat.div_(float(len(dataloader.dataset)))
    
    if shrinkage:
        pastcovmat, _ = rao_blackwell_ledoit_wolf(covmatrix=pastcovmat, num_data=float(len(dataloader.dataset)));
        overlapcovmat, _ = rao_blackwell_ledoit_wolf(covmatrix=overlapcovmat, num_data=float(len(dataloader.dataset)));
        futurecovmat, _ = rao_blackwell_ledoit_wolf(covmatrix=futurecovmat, num_data=float(len(dataloader.dataset)))
    return pastcovmat, overlapcovmat, futurecovmat


def sqrt_root_matrix(matrix=None, eps=1e-6):
    """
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
    eigenval, eigenvec = torch.linalg.eigh(matrix)
    _diag = torch.diag(1 / torch.sqrt(torch.abs(eigenval) + eps))
    _sqrt_matrix = torch.matmul(torch.matmul(eigenvec, _diag), eigenvec.T)
    
    return _sqrt_matrix


def whiten_data(dataloader, eps=1e-6, shrinkage=False):
    """
    Whiten the input data by the sqrt root of the covariance matrix. cov^{-0.5} * (data-data_mean)

    Parameters
    ----------
    dataloader: TensorDataset
        The input dataloader containing past-future transition pairs to be whiten
    eps: float, default:1e-12
        The epsilon coefficient to ensure numerical stabilities
    shrinkage: bool, default:True
        The bool value used to decide if the rao_blackwell_ledoit_wolf esimation method is used for covariance matrix calculation.
    Returns
    ----------
    whiten_data: torch.Tensor

    """
    
    past_mean, future_mean = _calculate_mean(dataloader=dataloader)
    c00, c0t, ctt = covariance(dataloader=dataloader, remove_mean=True, shrinkage=shrinkage)
    # this assumes you load everything onto ram: past_data, future_data = next(iter(dataloader))
    ################## FIX  ########################
    past_data, future_data = next(iter(dataloader))#
    ################################################
    past_data -= past_mean; future_data -= future_mean
    sqrt_c00 = sqrt_root_matrix(matrix=c00, eps=eps); sqrt_c11 = sqrt_root_matrix(matrix=ctt, eps=eps)
    
    past_data = past_data.mm(sqrt_c00); future_data = future_data.mm(sqrt_c11)
    
    whiten_data = torch.utils.data.TensorDataset(pastdata, futuredata)
    whiten_dataloader = torch.utils.data.DataLoader(dataset=whiten_data, batch_size=dataloader.batch_size, shuffle=True, num_workers=1)
    return whiten_dataloader
