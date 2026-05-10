import numpy as np
from scipy.interpolate import interp1d
from scipy.signal import fftconvolve

def calc_kernel_norm(kernel_extension, kernel_resolution, primary_fluence):
    """
    Calculate the normalization factor for the kernel by radial integration.
    Port of ppbkc_calcKernelNorm.m (mode = 'radialInt')
    
    Args:
        kernel_extension: scalar, e.g., 720 (pixels)
        kernel_resolution: scalar, e.g., 0.5 (mm)
        primary_fluence: 2D numpy array [radius, fluence]
        
    Returns:
        f_r_norm: 1D numpy array of length kernel_extension/2
    """
    dr = kernel_resolution
    # Number of radii elements
    n_radii = int(kernel_extension / 2)
    
    r = dr * np.arange(n_radii)
    r_mid = (r[:-1] + r[1:]) / 2.0
    
    # Interpolate primary fluence at r_mid
    f_interp = interp1d(primary_fluence[:, 0], primary_fluence[:, 1], 
                        kind='linear', bounds_error=False, fill_value=0.0)
    pf_mid = f_interp(r_mid)
    
    # Compute integral
    integral = dr * 2 * np.pi * r_mid * pf_mid
    
    # Interpolate data on original grid
    # In Matlab: fRNorm = 4*interp1(r_mid,int,r,'spline')'
    # The 'spline' in matlab interp1 is equivalent to cubic spline
    f_integral = interp1d(r_mid, integral, kind='cubic', bounds_error=False, fill_value='extrapolate')
    f_r_norm = 4.0 * f_integral(r)
    
    # Force the first element to be the center fluence value (avoiding zero or NaN from extrapolation)
    f_r_norm[0] = primary_fluence[0, 1]
    
    return f_r_norm

def output_factor_correction(output_factor, primary_fluence, kernel_extension, kernel_resolution, fwhm_gauss):
    """
    Correct output factors for small fields by modeling the finite source size.
    Port of ppbkc_outputFactorCorrection.m
    
    Args:
        output_factor: 2D numpy array [field_size, factor]
        primary_fluence: 2D numpy array [radius, fluence]
        kernel_extension: scalar, e.g., 720 (pixels)
        kernel_resolution: scalar, e.g., 0.5 (mm)
        fwhm_gauss: scalar, e.g., 6.0 (mm)
        
    Returns:
        corrected_of: 2D numpy array [field_size, corrected_factor]
    """
    sigma = fwhm_gauss / np.sqrt(8.0 * np.log(2.0)) # mm
    sigma_vox = sigma / kernel_resolution # voxels
    i_center = int(kernel_extension / 2)
    
    corrected_of = np.copy(output_factor)
    
    # Generate meshgrid
    # Matlab: [X,Y] = meshgrid(-kernelExtension/2+1:kernelExtension/2);
    x_range = np.arange(-i_center + 1, i_center + 1)
    X, Y = np.meshgrid(x_range, x_range)
    Z = np.sqrt(X**2 + Y**2) * kernel_resolution # distance in mm
    
    # Interpolate primary fluence to 2D grid
    f_interp = interp1d(primary_fluence[:, 0], primary_fluence[:, 1], 
                        kind='linear', bounds_error=False, fill_value=0.0)
    primflu_2d = f_interp(Z)
    
    for i in range(output_factor.shape[0]):
        fs = output_factor[i, 0]
        
        # Check condition for small fields
        if fs < 5.4 * np.sqrt(2.0) * sigma:
            # Field limits
            lower_limit = int(np.round(i_center - fs / 2.0 / kernel_resolution + 1)) - 1 # -1 for 0-based indexing
            upper_limit = int(np.floor(i_center + fs / 2.0 / kernel_resolution)) - 1
            
            # Ensure within bounds
            lower_limit = max(0, lower_limit)
            upper_limit = min(kernel_extension - 1, upper_limit)
            
            field_shape = np.zeros_like(primflu_2d)
            # Matlab includes the upper limit, so we use upper_limit + 1
            field_shape[lower_limit:upper_limit+1, lower_limit:upper_limit+1] = 1.0
            
            # Gaussian filter
            gauss_filter = (1.0 / (np.sqrt(2.0 * np.pi) * sigma_vox) * np.exp(-X**2 / (2.0 * sigma_vox**2))) * \
                           (1.0 / (np.sqrt(2.0 * np.pi) * sigma_vox) * np.exp(-Y**2 / (2.0 * sigma_vox**2)))
            
            # 2D FFT convolution
            # In matlab: fftshift( ifft2( fft2(fieldShape .*primflu) .* fft2(gaussFilter) ) )
            # In python we can just use scipy's fftconvolve with mode='same' to handle the shifts automatically
            # However, to be exact to Matlab's periodic convolution:
            f1 = np.fft.fft2(field_shape * primflu_2d, s=(kernel_extension, kernel_extension))
            f2 = np.fft.fft2(gauss_filter, s=(kernel_extension, kernel_extension))
            conv_res = np.fft.fftshift(np.fft.ifft2(f1 * f2).real)
            
            # Center value in Matlab is iCenter-1, because Matlab is 1-indexed. In Python it's iCenter-1.
            center_val = conv_res[i_center-1, i_center-1]
            
            if center_val != 0:
                corrected_of[i, 1] = output_factor[i, 1] / center_val
                
    return corrected_of
