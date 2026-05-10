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
    print("Setting up calculation geometry...")
    # Initialize Source, Block, and Phantom
    source = Source("varian_clinac_6MV")
    source.gantry = 0
    source.collimator = 0

    block = Block()
    block.set_square(10)  # 10x10 cm field

    phantom = SimplePhantom()

    # Calculation settings for a 6MV beam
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

    print("Running CCC Algorithm up to TERMA...")
    conehead = Conehead()
    conehead.calculate(source, block, phantom, settings)

    # Plot results
    print("Plotting Fluence and TERMA distributions...")
    index_y = conehead.dose_grid.size[1] // 2  # Central Coronal/Sagittal slice index depending on orientation

    fig, axs = plt.subplots(1, 2, figsize=(14, 6))

    # Plot Fluence
    im0 = axs[0].imshow(np.rot90(conehead.dose_grid_fluence[:, index_y, :]), cmap='inferno')
    axs[0].set_title(r"Primary Energy Fluence $\Psi(\mathbf{r})$")
    axs[0].axis('off')
    plt.colorbar(im0, ax=axs[0], label='Fluence (Arbitrary Units)')

    # Plot TERMA
    im1 = axs[1].imshow(np.rot90(conehead.dose_grid_terma[:, index_y, :]), cmap='viridis')
    axs[1].set_title("Total Energy Released per Mass (TERMA)")
    axs[1].axis('off')
    plt.colorbar(im1, ax=axs[1], label='TERMA (Arbitrary Units)')

    plt.suptitle("CCC Algorithm: Fluence to TERMA Transformation", fontsize=16)
    
    output_filename = "fluence_terma_plot.png"
    plt.savefig(output_filename, dpi=300, bbox_inches='tight')
    print(f"Saved plot to {output_filename}")

if __name__ == "__main__":
    main()
