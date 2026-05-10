import taichi as ti
import numpy as np
import math
import sys

# Use Metal for macOS, otherwise fallback to CPU or best available
if sys.platform == 'darwin':
    # On macOS, Metal is usually the best bet for GPU
    try:
        ti.init(arch=ti.metal)
    except:
        ti.init(arch=ti.cpu)
else:
    ti.init(arch=ti.gpu)

@ti.func
def ti_dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

@ti.func
def ti_line_block_plane_collision(ray_start, ray_direction, plane_normal, epsilon):
    plane_point = ti.Vector([0.0, 0.0, 0.0])
    ndotu = ti_dot(plane_normal, ray_direction)
    # Note: raising exceptions is not supported in ti.func, 
    # we'll return a flag or handle it differently if needed.
    # For now, we assume ndotu is non-zero as in the CUDA version.
    w = ray_start - plane_point
    si = -ti_dot(plane_normal, w) / ndotu
    pos_plane = w + si * ray_direction + plane_point
    return pos_plane

@ti.func
def ti_block_transmission(position, block_values):
    # Convert tenth of a mm
    px = ti.floor(position[0] * 100.0) + 2000.0
    py = ti.floor(position[1] * 100.0) + 2000.0

    transmission = 0.0
    if 0 <= px < 4000 and 0 <= py < 4000:
        transmission = block_values[int(px) - 1, int(py) - 1]
    return transmission

@ti.kernel
def hit_test_kernel(dose_grid_blocked: ti.template(), 
                    dose_grid_size: ti.types.vector(3, int), 
                    dose_grid_origin: ti.types.vector(3, float), 
                    dose_grid_spacing: ti.types.vector(3, float), 
                    source_position: ti.types.vector(3, float), 
                    source_v_y: ti.types.vector(3, float), 
                    source_transform: ti.types.matrix(3, 3, float), 
                    block_values: ti.template(), 
                    samples: int):
    for x, y, z in dose_grid_blocked:
        position = ti.Vector([
            dose_grid_origin[0] + dose_grid_spacing[0] * x,
            dose_grid_origin[1] + dose_grid_spacing[1] * y,
            dose_grid_origin[2] + dose_grid_spacing[2] * z
        ])

        offset = dose_grid_spacing / float(samples)
        block_factor = 0.0
        
        for ix, iy, iz in ti.ndrange(samples, samples, samples):
            pos_sample = ti.Vector([
                position[0] - dose_grid_spacing[0]/2.0 + offset[0]/2.0 + offset[0] * ix,
                position[1] - dose_grid_spacing[1]/2.0 + offset[1]/2.0 + offset[1] * iy,
                position[2] - dose_grid_spacing[2]/2.0 + offset[2]/2.0 + offset[2] * iz
            ])

            ray_direction = source_position - pos_sample
            pos_plane = ti_line_block_plane_collision(source_position, ray_direction, source_v_y, 1e-6)

            # Convert to source coords
            pos_block = source_transform @ pos_plane
            pos_block_2d = ti.Vector([pos_block[0], pos_block[2]])

            block_factor += ti_block_transmission(pos_block_2d, block_values)

        dose_grid_blocked[x, y, z] = block_factor / float(samples**3)

@ti.func
def ti_dda_3d(current_voxel_in, direction, dose_grid_spacing, dose_grid_size):
    # This is a bit different because Taichi doesn't allow returning dynamic arrays.
    # We'll need to pass in a structure or process locally.
    # Since d_eff and dose kernels use DDA, I'll inline the logic there.
    pass

@ti.kernel
def d_eff_kernel(dose_grid_size: ti.types.vector(3, int), 
                 dose_grid_origin: ti.types.vector(3, float), 
                 dose_grid_spacing: ti.types.vector(3, float), 
                 dose_grid_densities: ti.template(), 
                 source_position: ti.types.vector(3, float), 
                 d_eff: ti.template()):
    for x, y, z in d_eff:
        current_voxel = ti.Vector([x, y, z])
        voxel_pos = ti.Vector([
            dose_grid_origin[0] + dose_grid_spacing[0] * x,
            dose_grid_origin[1] + dose_grid_spacing[1] * y,
            dose_grid_origin[2] + dose_grid_spacing[2] * z
        ])

        ray_direction = source_position - voxel_pos
        mag = ray_direction.norm()
        ray_direction /= mag

        step = ti.Vector([1, 1, 1])
        for i in ti.static(range(3)):
            if ray_direction[i] < 0: step[i] = -1

        abs_dir = ti.abs(ray_direction)
        t = ti.Vector([0.0, 0.0, 0.0])
        delta_t = ti.Vector([0.0, 0.0, 0.0])
        big_number = 1e9

        for i in ti.static(range(3)):
            if abs_dir[i] == 0:
                t[i] = big_number
                delta_t[i] = big_number
            else:
                t[i] = (dose_grid_spacing[i] / 2.0) / abs_dir[i]
                delta_t[i] = dose_grid_spacing[i] / abs_dir[i]

        xmax, ymax, zmax = dose_grid_size
        local_d_eff = 0.0
        t_prev = 0.0
        
        # Iterative DDA
        while 0 <= current_voxel[0] < xmax and 0 <= current_voxel[1] < ymax and 0 <= current_voxel[2] < zmax:
            density = dose_grid_densities[current_voxel[0], current_voxel[1], current_voxel[2]]
            
            t_next = 0.0
            if t[0] < t[1]:
                if t[0] < t[2]:
                    t_next = t[0]
                    t[0] += delta_t[0]
                    current_voxel[0] += step[0]
                else:
                    t_next = t[2]
                    t[2] += delta_t[2]
                    current_voxel[2] += step[2]
            else:
                if t[1] < t[2]:
                    t_next = t[1]
                    t[1] += delta_t[1]
                    current_voxel[1] += step[1]
                else:
                    t_next = t[2]
                    t[2] += delta_t[2]
                    current_voxel[2] += step[2]
            
            local_d_eff += density * (t_next - t_prev)
            t_prev = t_next
            
        d_eff[x, y, z] = local_d_eff

@ti.kernel
def oad_kernel(dose_grid_oad: ti.template(),
               dose_grid_size: ti.types.vector(3, int),
               dose_grid_origin: ti.types.vector(3, float),
               dose_grid_spacing: ti.types.vector(3, float),
               source_position: ti.types.vector(3, float),
               source_sad: float,
               source_transform: ti.types.matrix(3, 3, float),
               source_v_y: ti.types.vector(3, float)):
    for x, y, z in dose_grid_oad:
        position = ti.Vector([
            dose_grid_origin[0] + dose_grid_spacing[0] * x,
            dose_grid_origin[1] + dose_grid_spacing[1] * y,
            dose_grid_origin[2] + dose_grid_spacing[2] * z
        ])
        distance = source_position - position
        pos_plane = ti_line_block_plane_collision(source_position, distance, source_v_y, 1e-6)
        pos_source = source_transform @ pos_plane
        dose_grid_oad[x, y, z] = ti.sqrt(pos_source[0]**2 + pos_source[2]**2)

@ti.kernel
def fluence_kernel(dose_grid_fluence: ti.template(),
                   dose_grid_oad: ti.template(),
                   dose_grid_blocked: ti.template(),
                   dose_grid_size: ti.types.vector(3, int),
                   dose_grid_origin: ti.types.vector(3, float),
                   dose_grid_spacing: ti.types.vector(3, float),
                   source_position: ti.types.vector(3, float),
                   source_sad: float,
                   sPri: float, zAnn: float, sAnn: float, rInner: float, rOuter: float,
                   zExp: float, sExp: float, kExp: float):
    for x, y, z in dose_grid_fluence:
        position = ti.Vector([
            dose_grid_origin[0] + dose_grid_spacing[0] * x,
            dose_grid_origin[1] + dose_grid_spacing[1] * y,
            dose_grid_origin[2] + dose_grid_spacing[2] * z
        ])
        distance = source_position - position
        mag = distance.norm()
        oad = dose_grid_oad[x, y, z]

        fluence_point = sPri * (source_sad / mag)**2

        fluence_ann = 0.0
        r_ann = oad * zAnn / source_sad
        if rInner <= r_ann <= rOuter:
            fluence_ann = sAnn * (source_sad - zAnn)**2 / (mag - zAnn)**2

        oad_clamped = ti.max(oad, 2.0)
        r_exp = oad_clamped * zExp / source_sad
        fluence_exp = sExp / r_exp * ti.exp(-kExp * r_exp) * (source_sad - zExp)**2 / (mag - zExp)**2

        dose_grid_fluence[x, y, z] = (fluence_point + fluence_ann + fluence_exp) * dose_grid_blocked[x, y, z]

@ti.kernel
def terma_kernel(dose_grid_terma: ti.template(),
                 dose_grid_blocked: ti.template(),
                 dose_grid_fluence: ti.template(),
                 dose_grid_d_eff: ti.template(),
                 energy: ti.template(),
                 energy_weights: ti.template(),
                 mu_w: ti.template(),
                 f_soften: ti.template(),
                 f_horn: ti.template()):
    for x, y, z in dose_grid_terma:
        terma = 0.0
        for i in range(energy.shape[0]):
            terma += energy_weights[i] * dose_grid_fluence[x, y, z] * ti.exp(
                -mu_w[i] * f_soften[x, y, z] * dose_grid_d_eff[x, y, z]
            ) * energy[i] * mu_w[i] * f_horn[x, y, z]
        dose_grid_terma[x, y, z] = terma * dose_grid_blocked[x, y, z]

@ti.kernel
def dose_kernel(dose_grid_dose: ti.template(),
                dose_grid_spacing: ti.types.vector(3, float),
                dose_grid_size: ti.types.vector(3, int),
                dose_grid_terma: ti.template(),
                kernel_thetas: ti.template(),
                kernel_phis: ti.template(),
                kernel_cum: ti.template()):
    for x, y, z in dose_grid_terma:
        T = dose_grid_terma[x, y, z]
        if T > 0:
            for i, j in ti.ndrange(kernel_thetas.shape[0], kernel_phis.shape[0]):
                theta_rad = kernel_thetas[i] * math.pi / 180.0
                phi_rad = kernel_phis[j] * math.pi / 180.0
                
                direction = ti.Vector([
                    ti.cos(theta_rad) * ti.sin(phi_rad),
                    ti.cos(phi_rad),
                    ti.sin(theta_rad) * ti.sin(phi_rad)
                ])
                direction = direction.normalized()

                # DDA traversal
                current_voxel = ti.Vector([x, y, z])
                step = ti.Vector([1, 1, 1])
                for k in ti.static(range(3)):
                    if direction[k] < 0: step[k] = -1

                abs_dir = ti.abs(direction)
                t = ti.Vector([0.0, 0.0, 0.0])
                delta_t = ti.Vector([0.0, 0.0, 0.0])
                for k in ti.static(range(3)):
                    if abs_dir[k] == 0:
                        t[k] = 1e9
                        delta_t[k] = 1e9
                    else:
                        t[k] = (dose_grid_spacing[k] / 2.0) / abs_dir[k]
                        delta_t[k] = dose_grid_spacing[k] / abs_dir[k]

                t_prev = 0.0
                while 0 <= current_voxel[0] < dose_grid_size[0] and \
                      0 <= current_voxel[1] < dose_grid_size[1] and \
                      0 <= current_voxel[2] < dose_grid_size[2]:
                    
                    t_next = 0.0
                    if t[0] < t[1]:
                        if t[0] < t[2]:
                            t_next = t[0]; t[0] += delta_t[0]; current_voxel[0] += step[0]
                        else:
                            t_next = t[2]; t[2] += delta_t[2]; current_voxel[2] += step[2]
                    else:
                        if t[1] < t[2]:
                            t_next = t[1]; t[1] += delta_t[1]; current_voxel[1] += step[1]
                        else:
                            t_next = t[2]; t[2] += delta_t[2]; current_voxel[2] += step[2]

                    # Map t_next to kernel index (0.1 mm resolution)
                    idx = int(ti.abs(ti.floor(t_next * 100.0 - 5.0)))
                    if idx > 5995: idx = 5995
                    
                    k_val = 0.0
                    if t_prev == 0.0:
                        k_val = kernel_cum[j, idx]
                    else:
                        idx_prev = int(ti.abs(ti.floor(t_prev * 100.0 - 5.0)))
                        if idx_prev > 5995: idx_prev = 5995
                        k_val = kernel_cum[j, idx] - kernel_cum[j, idx_prev]
                    
                    # Atomic add to target voxel
                    # In Taichi, += on a global field is atomic if the loop is parallel
                    dose_grid_dose[current_voxel[0], current_voxel[1], current_voxel[2]] += T * k_val
                    t_prev = t_next
