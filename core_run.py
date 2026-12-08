import matplotlib.pyplot as plt
import numpy as np
from mesh import make_circle_mesh, refine_mesh
from solver import build_matrices, power_iteration
from material_props import materials, FUEL, WATER

assembly_map = make_circle_mesh(4, [2,3,4])
cell_map, h = refine_mesh(assembly_map, 8)
A1, A2, F1, F2, S12 = build_matrices(cell_map, h, materials, bc="marshak")
k, phi1, phi2, n_it = power_iteration(A1, A2, F1, F2, S12)
print(k, n_it)
power = F1 * phi1 + F2 * phi2
fuel = (cell_map.flatten() >= FUEL)
peaking = power[fuel].max() / power[fuel].mean()

phi1_map = phi1.reshape(cell_map.shape)
phi2_map = phi2.reshape(cell_map.shape)


fig, axes = plt.subplots(1, 2, figsize=(10, 4))
im0 = axes[0].imshow(phi1_map)
axes[0].set_title("fast flux")
fig.colorbar(im0, ax=axes[0])
im1 = axes[1].imshow(phi2_map)
axes[1].set_title("thermal flux")
fig.colorbar(im1, ax=axes[1])
plt.show()

print(phi1.min(), phi2.min())


refinement = [8, 16, 32, 64]
k_vals = []
for n in refinement:
    cell_map_n, h_n = refine_mesh(assembly_map, n)
    A1, A2, F1, F2, S12 = build_matrices(cell_map_n, h_n, materials, bc="marshak")
    k_n, phi1_n, phi2_n, n_it_n = power_iteration(A1, A2, F1, F2, S12)
    k_vals.append(k_n)
    print(n, h_n, k_n, n_it_n)


for i in range(len(k_vals) - 2):
    k_c, k_m, k_f = k_vals[i], k_vals[i+1], k_vals[i+2]   
    p = np.log((k_c - k_m) / (k_m - k_f)) / np.log(2)
    k_rich = k_f + (k_f - k_m) / (2**p - 1)                
    err_f = abs(k_f - k_m) / (2**p - 1)                    
    print(f"n = {refinement[i]},{refinement[i+1]},{refinement[i+2]}:  "
          f"p = {p:.3f}   k_extrap = {k_rich:.8f}   err_fine = {err_f:.2e}")