import os
import sys
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from conehead.source import Source
from conehead.block import Block
from conehead.phantom import SimplePhantom
from conehead.conehead import Conehead

def main():
    print("Setting up calculation geometry for heterogeneous phantom...")
    # Initialize Source, Block, and Phantom
    source = Source("varian_clinac_6MV")
    source.gantry = 0
    source.collimator = 0

    block = Block()
    block.set_square(10)  # 10x10 cm field

    # Use the simple phantom but introduce a high-density "bone" region
    phantom = SimplePhantom()
    # Assuming shape is [201, 201, 201] from SimplePhantom definition
    # Insert a 4x4x4 cm high density block (e.g. bone, density = 1.8) in the center
    cx, cy, cz = 100, 100, 100
    r = 20  # 20 voxels * 0.2 cm = 4 cm
    phantom.densities[cx-r:cx+r, cy-r:cy+r, cz-r:cz+r] = 1.85  # Bone density

    # Insert a low density "lung" region
    phantom.densities[cx+r+10:cx+r+50, cy-r:cy+r, cz-r:cz+r] = 0.25  # Lung density

    # Calculation settings
    settings = {
        'sPri': 0.90924,
        'sAnn': 2.887e-3,
        'zAnn': 4.0,
        'rInner': 0.2,
        'rOuter': 1.4,
        'zExp': 12.5,
        'sExp': 8.289e-3,
        'kExp': 0.4816,
        'softRatio': 0.0025,
        'softLimit': 20,
        'hornRatio': 0.0065,
        'fluenceResampling': 3,
        'energy_weights': {
            "0.5": 0.08196,
            "1.0": 0.12385,
            "1.5": 0.10605,
            "2.0": 0.08307,
            "2.5": 0.05881,
            "3.0": 0.03911,
            "3.5": 0.02131,
            "4.0": 0.02426,
            "4.5": 0.0,
            "5.0": 0.00881,
            "5.5": 0.0,
            "6.0": 0.00498,
        }    
    }

    print("Running full CCC Algorithm convolution... (This may take a minute)")
    conehead = Conehead()
    conehead.calculate(source, block, phantom, settings)

    print("Plotting Effective Depth and Convolution Dose...")
    index_y = conehead.dose_grid.size[1] // 2

    fig, axs = plt.subplots(1, 3, figsize=(18, 6))

    # Plot Physical Density
    im0 = axs[0].imshow(np.rot90(conehead.dose_grid_densities[:, index_y, :]), cmap='bone')
    axs[0].set_title("Physical Density $\\rho$ (Heterogeneous Phantom)")
    axs[0].axis('off')
    plt.colorbar(im0, ax=axs[0], label='Density (g/cm³)')

    # Plot Effective Depth
    im1 = axs[1].imshow(np.rot90(conehead.dose_grid_d_eff[:, index_y, :]), cmap='magma')
    axs[1].set_title("Radiologic Effective Depth $d_{eff}$ (Ray-tracing)")
    axs[1].axis('off')
    plt.colorbar(im1, ax=axs[1], label='Effective Depth (cm)')

    # Plot Convolution Dose
    im2 = axs[2].imshow(np.rot90(conehead.dose_grid_dose[:, index_y, :]), cmap='jet')
    axs[2].set_title(r"Final Superposition Dose $D(\mathbf{r})$")
    axs[2].axis('off')
    plt.colorbar(im2, ax=axs[2], label='Relative Dose')

    plt.suptitle("CCC Algorithm: 3D Ray-tracing & Convolution in Heterogeneous Media", fontsize=16)
    
    output_filename = "convolution_dose_plot.png"
    plt.savefig(output_filename, dpi=300, bbox_inches='tight')
    print(f"Saved plot to {output_filename}")

if __name__ == "__main__":
    main()
