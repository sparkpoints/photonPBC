import os
import argparse
import json
import numpy as np
from datetime import datetime
from scipy.interpolate import interp1d

from data_loader import load_all_data
from kernel_calc import calc_kernel_norm, output_factor_correction
from pbkc_core import fit_mu_and_betas, generate_kernels
from visualization import plot_tpr, plot_output_factor, plot_primary_fluence, plot_kernels

def generate_base_data(input_dir, machine_name, output_dir=None, generate_plots=True):
    """
    Main pipeline to generate base data.
    """
    print(f"Loading data from {input_dir}...")
    data = load_all_data(input_dir)
    params = data['params']
    
    # Optional plotting of raw data
    if generate_plots:
        if output_dir and not os.path.exists(output_dir):
            os.makedirs(output_dir)
            
        print("Generating raw data plots...")
        plot_tpr(data['tpr_field_sizes'], data['tpr_depths'], data['tpr'], output_dir)
        plot_primary_fluence(data['primary_fluence'], output_dir)
        
    print("Fitting mu and betas...")
    mu, betas, ix = fit_mu_and_betas(data['tpr_depths'], data['tpr'])
    print(f"Fitted mu: {mu:.6f}")
    print(f"Fitted betas: {betas}")
    
    print("Calculating kernel norm...")
    kernel_extension = 720
    kernel_resolution = 0.5
    kernel_norm = calc_kernel_norm(kernel_extension, kernel_resolution, data['primary_fluence'])
    
    print("Applying output factor correction...")
    fwhm = params.get('fwhm_gauss', 6.0)
    corrected_of_data = output_factor_correction(data['output_factor'], data['primary_fluence'],
                                                 kernel_extension, kernel_resolution, fwhm)
    
    if generate_plots:
        plot_output_factor(data['output_factor'], corrected_of_data, output_dir)
        
    print("Generating kernels...")
    # Equivalent field sizes for circular fields
    n_radii = int(kernel_extension / 2)
    equivalent_field_sizes = np.arange(1, n_radii + 1) * kernel_resolution * np.sqrt(np.pi)
    
    # Corrected OF at equi field sizes
    f_interp_of = interp1d(corrected_of_data[:, 0], corrected_of_data[:, 1], 
                           kind='linear', fill_value='extrapolate')
    corrected_of_equi = f_interp_of(equivalent_field_sizes)
    
    kernel_pos = kernel_resolution * np.arange(n_radii)
    
    sad = params.get('SAD', 1000.0)
    
    kernels = generate_kernels(
        data['tpr_field_sizes'], data['tpr_depths'], data['tpr'],
        mu, betas, ix,
        kernel_norm, corrected_of_equi, equivalent_field_sizes,
        sad, kernel_pos
    )
    
    if generate_plots:
        print("Generating kernel plots...")
        # Plot kernels for SSD 870mm (index 870-499 = 371)
        target_ssd = 870
        for k in kernels:
            if k['SSD'] == target_ssd:
                plot_kernels(kernel_pos, k, target_ssd, output_dir)
                break
                
    # Build final output dictionary (similar to matlab structure)
    machine = {
        'meta': {
            'radiationMode': 'photons',
            'dataType': '-',
            'created_on': datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            'created_by': 'pbkc',
            'description': f'photon pencil beam kernels calculated for custom data',
            'name': machine_name,
            'SAD': sad,
            'SCD': params.get('source_collimator_distance', 345.0)
        },
        'data': {
            'energy': params.get('photon_energy', 6.0),
            'kernelPos': kernel_pos.tolist(),
            'fwhm': fwhm,
            'electronRangeIntensity': params.get('electron_range_intensity', 0.0),
            'm': float(mu),
            'betas': betas.tolist(),
            'kernel': []
        }
    }
    
    for k in kernels:
        machine['data']['kernel'].append({
            'SSD': k['SSD'],
            'kernel1': k['kernel1'].tolist(),
            'kernel2': k['kernel2'].tolist(),
            'kernel3': k['kernel3'].tolist(),
            'kernel4': k['kernel4'].tolist()
        })
        
    out_file = os.path.join(output_dir if output_dir else '.', f'photons_{machine_name}.json')
    print(f"Saving generated machine data to {out_file}...")
    with open(out_file, 'w') as f:
        json.dump({'machine': machine}, f, indent=2)
        
    print("Done!")
    return machine

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Generate Photon Pencil Beam Kernels.')
    parser.add_argument('input_dir', help='Directory containing the input .dat files (tpr.dat, of.dat, etc.)')
    parser.add_argument('machine_name', help='Name of the machine for the output data')
    parser.add_argument('--output_dir', default='./output', help='Directory to save output files and plots')
    parser.add_argument('--no_plots', action='store_true', help='Disable plot generation')
    
    args = parser.parse_args()
    
    generate_base_data(args.input_dir, args.machine_name, args.output_dir, not args.no_plots)
