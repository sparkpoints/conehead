import os
import sys
import numpy as np
import matplotlib.pyplot as plt

# Add parent directory to path so we can import conehead
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from conehead.kernel import KernelMono

def main():
    print("Loading Monte Carlo Point Dose Kernel data...")
    # Load 6.0 MeV kernel as an example
    # Ensure this is run from the root directory or adjust the path appropriately
    kernel_path = os.path.join("kernels", "6.0MeV", "6.0MeV.egslst")
    if not os.path.exists(kernel_path):
        # Fallback to absolute path if run from tests dir
        kernel_path = os.path.join(os.path.dirname(__file__), "..", "kernels", "6.0MeV", "6.0MeV.egslst")
        
    kernel = KernelMono(kernel_path)

    print(f"Loaded Kernel with Energy: {kernel.energy} MeV")
    
    # Plotting Cumulative Kernel vs Radius for a few specific angles
    # Angles available: 48 cones (typically from 0 to 180 degrees)
    radii = np.linspace(0.05, 60.0, 5996)
    
    plt.figure(figsize=(10, 6))
    
    # Select a few interesting cone indices
    # index 0 is forward directed (primary), higher indices are lateral/backscatter
    indices_to_plot = [0, 4, 8, 16, 30, 47]
    
    for idx in indices_to_plot:
        angle = kernel.angles[idx]
        cumulative_data = kernel.kernel_cum[idx, :]
        plt.plot(radii, cumulative_data, label=f"Angle: {angle:.2f}°")
        
    plt.title("CCC Algorithm: Cumulative Point Dose Kernel (6.0 MeV)")
    plt.xlabel("Radiologic Depth $r \\cdot \\rho$ (cm)")
    plt.ylabel("Cumulative Energy Deposition Fraction")
    plt.xlim([0, 10]) # Zoom in on the first 10 cm where most energy deposits
    plt.grid(True, linestyle='--', alpha=0.7)
    plt.legend()
    
    output_filename = "kernel_cumulative_plot.png"
    plt.savefig(output_filename, dpi=300, bbox_inches='tight')
    print(f"Saved plot to {output_filename}")

if __name__ == "__main__":
    main()
