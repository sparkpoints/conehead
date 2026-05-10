import numpy as np
import pytest
from conehead.conehead import Conehead
from conehead.source import Source
from conehead.block import Block
from conehead.phantom import SimplePhantom

def test_conehead_calculate_metal():
    # Setup a simple source
    source = Source("varian_clinac_6MV")
    source.position = np.array([0, 100, 0], dtype=np.float32)
    source.rotation = np.array([0, 0, 0], dtype=np.float32)
    
    # Setup a simple block (fully open)
    block = Block()
    block.block_values = np.ones((4000, 4000), dtype=np.float32)
    
    # Setup a simple phantom
    phantom = SimplePhantom()
    phantom.size = np.array([32, 32, 32], dtype=np.int32)
    phantom.origin = np.array([-16, -16, -16], dtype=np.float32)
    phantom.spacing = np.array([1, 1, 1], dtype=np.float32)
    phantom.densities = np.ones((32, 32, 32), dtype=np.float32)
    
    # Settings
    settings = {
        'fluenceResampling': 1,
        'softLimit': 20.0,
        'softRatio': 0.0025,
        'hornRatio': 0.0025,
        'energy_weights': {'6.0': 1.0},
        'sPri': 1.0,
        'zAnn': 1.0,
        'sAnn': 1.0,
        'rInner': 0.0,
        'rOuter': 10.0,
        'zExp': 1.0,
        'sExp': 1.0,
        'kExp': 1.0
    }
    
    conehead = Conehead()
    # This should trigger the Taichi Metal backend on macOS
    try:
        # Mocking plt.show to avoid blocking
        import matplotlib.pyplot as plt
        plt.show = lambda: None
        
        conehead.calculate(source, block, phantom, settings)
        
        # Verify that we got some dose values
        assert conehead.dose_grid_dose.shape == (32, 32, 32)
        assert np.any(conehead.dose_grid_dose > 0)
        print("Metal calculation successful!")
        
    except Exception as e:
        pytest.fail(f"Metal calculation failed with error: {e}")

if __name__ == "__main__":
    test_conehead_calculate_metal()
