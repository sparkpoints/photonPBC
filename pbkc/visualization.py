import matplotlib.pyplot as plt
import os

def plot_tpr(field_sizes, depths, tpr, output_dir=None):
    """
    Plot TPR data.
    """
    plt.figure(figsize=(10, 6))
    for i in range(len(field_sizes)):
        if field_sizes[i] == 0:
            label = 'field size = 0 (interp)'
        else:
            label = f'field size = {field_sizes[i]}'
        plt.plot(depths, tpr[:, i], label=label)
        
    plt.title('TPR')
    plt.xlabel('Depth [mm]')
    plt.ylabel('a.u.')
    plt.grid(True, which='both', linestyle='--', linewidth=0.5)
    
    # Put a legend to the right of the current axis
    plt.legend(loc='center left', bbox_to_anchor=(1, 0.5), fontsize='small')
    plt.tight_layout()
    
    if output_dir:
        plt.savefig(os.path.join(output_dir, 'tpr_plot.png'))
    else:
        plt.show()
    plt.close()

def plot_output_factor(of_data, corrected_of=None, output_dir=None):
    """
    Plot Output Factor data.
    """
    plt.figure(figsize=(8, 6))
    plt.plot(of_data[:, 0], of_data[:, 1], 'o-', label='Original')
    
    if corrected_of is not None:
        plt.plot(corrected_of[:, 0], corrected_of[:, 1], 'x--', label='Corrected')
        
    plt.title('Output Factor')
    plt.xlabel('Field Size [mm]')
    plt.ylabel('a.u.')
    plt.grid(True, which='both', linestyle='--', linewidth=0.5)
    plt.legend()
    plt.tight_layout()
    
    if output_dir:
        plt.savefig(os.path.join(output_dir, 'output_factor_plot.png'))
    else:
        plt.show()
    plt.close()

def plot_primary_fluence(pf_data, output_dir=None):
    """
    Plot Primary Fluence data.
    """
    plt.figure(figsize=(8, 6))
    plt.plot(pf_data[:, 0], pf_data[:, 1], '-')
    plt.title('Primary Fluence')
    plt.xlabel('Radius [mm]')
    plt.ylabel('a.u.')
    plt.grid(True, which='both', linestyle='--', linewidth=0.5)
    plt.tight_layout()
    
    if output_dir:
        plt.savefig(os.path.join(output_dir, 'primary_fluence_plot.png'))
    else:
        plt.show()
    plt.close()

def plot_kernels(kernel_pos, kernel_data_ssd, ssd_value, output_dir=None):
    """
    Plot computed kernels for a specific SSD.
    """
    plt.figure(figsize=(10, 6))
    
    # semilogx plot
    plt.semilogx(kernel_pos, kernel_data_ssd['kernel1'], 'r', label='kernel 1')
    plt.plot(kernel_pos, kernel_data_ssd['kernel2'], 'b', label='kernel 2')
    plt.plot(kernel_pos, kernel_data_ssd['kernel3'], 'g', label='kernel 3')
    if 'kernel4' in kernel_data_ssd:
        plt.plot(kernel_pos, kernel_data_ssd['kernel4'], 'm', label='kernel 4')
        
    plt.title(f'Pencil Beam Kernels (SSD = {ssd_value} mm)')
    plt.xlabel('Radius [mm]')
    plt.ylabel('a.u.')
    
    # Typical y limits for kernels
    plt.ylim(-1e-4, 10e-4)
    # Typical x limits
    plt.xlim(0.1, 250)
    
    plt.grid(True, which='both', linestyle='--', linewidth=0.5)
    plt.legend()
    plt.tight_layout()
    
    if output_dir:
        plt.savefig(os.path.join(output_dir, f'kernels_ssd_{ssd_value}.png'))
    else:
        plt.show()
    plt.close()
