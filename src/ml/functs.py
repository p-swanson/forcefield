# AD 2/26/2026 IC XC NIKA
"""
functions (copied) from yunrui et al.
and deeptime. 
I spruced them up when needed to inprove
efficiency/memory/readability/beauty etc.
"""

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
    :param matrix: torch.Tensor, default=None
    The input matrix to be calculated
    :param eps: float, default:1e-6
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


