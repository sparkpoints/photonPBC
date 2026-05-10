import numpy as np
from scipy.optimize import minimize
from scipy.interpolate import interp1d, griddata

def fit_mu_and_betas(tpr_depths, tpr):
    """
    Calculate mu and beta parameters from TPR data.
    Port of the core parameter fitting from ppbkc.m / ppbkc_generateBaseData.m
    """
    # Find max position in TPR
    tpr_max = np.max(tpr, axis=0)
    tpr_max_ix = np.argmax(tpr, axis=0)
    
    # mean max position in mm
    mean_max_pos_mm = np.ceil(np.mean(tpr_depths[tpr_max_ix]))
    
    # tpr_0 is the TPR for field size 0, normalized by its maximum
    tpr_0 = tpr[:, 0] / tpr_max[0]
    
    # compute mu for TPR0 with exponential fit, only use data points behind max
    ix = np.argmin(np.abs(tpr_depths - mean_max_pos_mm))
    
    depths_tail = tpr_depths[ix+1:]
    tpr_0_tail = tpr_0[ix+1:]
    
    # linear fit to log of tpr
    f_sx = np.sum(depths_tail)
    f_sxx = np.sum(depths_tail**2)
    f_tmp = -np.log(tpr_0_tail)
    f_sy = np.sum(f_tmp)
    f_sxy = np.sum(f_tmp * depths_tail)
    
    n_tail = len(tpr_0_tail)
    mu = (f_sxy - ((f_sx * f_sy) / n_tail)) / (f_sxx - ((f_sx**2) / n_tail))
    
    # compute betas
    def max_pos_fun(x):
        # To avoid division by zero or negative log:
        if x <= 0 or x == mu:
            return 1e6
        return (np.log(mu) - np.log(x)) / (mu - x)
        
    betas = np.zeros(3)
    
    res1 = minimize(lambda x: (max_pos_fun(x[0]) - mean_max_pos_mm)**2, x0=[1.0], bounds=[(1e-5, None)])
    betas[0] = res1.x[0]
    
    res2 = minimize(lambda x: (max_pos_fun(x[0]) - (mean_max_pos_mm + 1.0/mu)/2.0)**2, x0=[1.0], bounds=[(1e-5, None)])
    betas[1] = res2.x[0]
    
    res3 = minimize(lambda x: (max_pos_fun(x[0]) - 1.0/mu)**2, x0=[1.0], bounds=[(1e-5, None)])
    betas[2] = res3.x[0]
    
    return mu, betas, ix

def calculate_depth_dose_components(mu, betas, depths_tail):
    """
    Calculate the 3 primary and scatter depth dose components D_1, D_2, D_3
    """
    D_1 = (betas[0] / (betas[0] - mu)) * (np.exp(-mu * depths_tail) - np.exp(-betas[0] * depths_tail))
    D_2 = (betas[1] / (betas[1] - mu)) * (np.exp(-mu * depths_tail) - np.exp(-betas[1] * depths_tail))
    D_3 = (betas[2] / (betas[2] - mu)) * (np.exp(-mu * depths_tail) - np.exp(-betas[2] * depths_tail))
    
    return D_1, D_2, D_3

def generate_kernels(tpr_field_sizes, tpr_depths, tpr, mu, betas, ix, 
                     kernel_norm, corrected_of_equi, equi_field_sizes, SAD, kernel_pos):
    """
    Iterate over SSDs and generate kernels for each SSD.
    """
    kernels = []
    
    # Pre-calculate components for W_ri
    depths_tail = tpr_depths[ix+1:]
    D_1, D_2, D_3 = calculate_depth_dose_components(mu, betas, depths_tail)
    D_matrix = np.column_stack((D_1, D_2, D_3)) # shape (N_tail, 3)
    mx1 = D_matrix.T @ D_matrix
    
    for i in range(501):
        ssd = i + 499 # SSD from 499 to 1000 mm
        
        # Scale TPR
        field_size_scale_factor = (ssd + tpr_depths) / SAD
        
        # We need to interpolate 2D TPR data
        # Matlab: interp2(tprFieldSizes, tprDepths, tpr, fieldSizeScaleFactorTpr*tprFieldSizes, tprDepths*ones(1,numel(tprFieldSizes)), 'spline')
        # In Python we can do this row by row
        scaled_tpr = np.zeros_like(tpr)
        for j in range(len(tpr_depths)):
            scaled_fs = field_size_scale_factor[j] * tpr_field_sizes
            
            # Create interpolator for the j-th depth
            f_interp = interp1d(tpr_field_sizes, tpr[j, :], kind='cubic', fill_value='extrapolate', bounds_error=False)
            scaled_tpr[j, :] = f_interp(scaled_fs)
            
        scaled_tpr_tail = scaled_tpr[ix+1:, :]
        
        # Compute weights W_ri
        mx2 = D_matrix.T @ scaled_tpr_tail
        W_ri = np.linalg.solve(mx1, mx2).T # shape (len(field_sizes), 3)
        
        # Adding 4th component
        W_ri_4 = tpr[0, :] / tpr[0, 0]
        W_ri = np.column_stack((W_ri, W_ri_4)) # shape (len(field_sizes), 4)
        
        # Interpolate W_ri to equivalent field sizes
        D_splines = []
        for k in range(4):
            f_interp = interp1d(tpr_field_sizes, W_ri[:, k], kind='cubic', fill_value='extrapolate')
            D_splines.append(f_interp(equi_field_sizes))
            
        D_1_spline, D_2_spline, D_3_spline, D_4_spline = D_splines
        
        # Calculate gradients
        def calc_grad(D_spline):
            grad = np.zeros(len(D_spline))
            grad[0] = corrected_of_equi[0] * D_spline[0]
            grad[1:] = np.diff(corrected_of_equi * D_spline)
            return grad
            
        f_grad_fit_par_1 = calc_grad(D_1_spline)
        f_grad_fit_par_2 = calc_grad(D_2_spline)
        f_grad_fit_par_3 = calc_grad(D_3_spline)
        f_grad_fit_par_4 = calc_grad(D_4_spline)
        
        kernel1 = f_grad_fit_par_1 / kernel_norm
        kernel2 = f_grad_fit_par_2 / kernel_norm
        kernel3 = f_grad_fit_par_3 / kernel_norm
        kernel4 = f_grad_fit_par_4 / kernel_norm
        
        kernels.append({
            'SSD': ssd,
            'kernel1': kernel1,
            'kernel2': kernel2,
            'kernel3': kernel3,
            'kernel4': kernel4
        })
        
    return kernels
