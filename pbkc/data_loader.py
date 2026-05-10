import numpy as np
import os

def load_parameters(file_path):
    """
    Load parameters from params.dat
    Returns a dictionary of parameters.
    """
    params = {}
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) >= 2:
                key = parts[0]
                value = float(parts[1])
                params[key] = value
    return params

def load_tpr(file_path):
    """
    Load TPR data from tpr.dat
    Returns:
        field_sizes (1D numpy array)
        depths (1D numpy array)
        tpr (2D numpy array of shape (len(depths), len(field_sizes)))
    """
    data = []
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            data.append([float(x) for x in parts])
    
    data = np.array(data)
    
    # Check if field size 0 is included, if not, interpolate
    field_sizes_raw = data[0, 1:]
    
    if field_sizes_raw[0] != 0.0:
        # We need to interpolate field size 0
        from scipy.interpolate import interp1d
        
        # Original depths and TPR values
        depths = data[1:, 0]
        tpr_raw = data[1:, 1:]
        
        # Interpolate TPR at field size 0 for each depth
        tpr_zero = np.zeros(len(depths))
        for i in range(len(depths)):
            # interp1d with fill_value="extrapolate"
            f = interp1d(field_sizes_raw, tpr_raw[i, :], kind='linear', fill_value='extrapolate')
            tpr_zero[i] = f(0.0)
            
        field_sizes = np.insert(field_sizes_raw, 0, 0.0)
        tpr = np.column_stack((tpr_zero, tpr_raw))
    else:
        field_sizes = field_sizes_raw
        depths = data[1:, 0]
        tpr = data[1:, 1:]
        
    return field_sizes, depths, tpr

def load_output_factor(file_path):
    """
    Load output factor data from of.dat
    Returns:
        of_data (2D numpy array with columns: [field_size, output_factor])
    """
    data = []
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            data.append([float(x) for x in parts])
    return np.array(data)

def load_primary_fluence(file_path):
    """
    Load primary fluence data from primflu.dat
    Returns:
        pf_data (2D numpy array with columns: [radius, fluence])
    """
    data = []
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            data.append([float(x) for x in parts])
    return np.array(data)

def load_all_data(input_dir):
    """
    Helper to load all base data from an input directory.
    """
    params = load_parameters(os.path.join(input_dir, 'params.dat'))
    field_sizes, depths, tpr = load_tpr(os.path.join(input_dir, 'tpr.dat'))
    of_data = load_output_factor(os.path.join(input_dir, 'of.dat'))
    pf_data = load_primary_fluence(os.path.join(input_dir, 'primflu.dat'))
    
    return {
        'params': params,
        'tpr_field_sizes': field_sizes,
        'tpr_depths': depths,
        'tpr': tpr,
        'output_factor': of_data,
        'primary_fluence': pf_data
    }
