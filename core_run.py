import matplotlib.pyplot as plt
import numpy as np
from mesh import make_circle_mesh, refine_mesh
from solver import build_matrices, power_iteration
from material_props import materials, FUEL, WATER

assembly_map = make_circle_mesh(4, 1)
cell_map, h = refine_mesh(assembly_map, 8)
A1, A2, F1, F2, S12 = build_matrices(cell_map, h, materials, bc="marshak")
k, phi1, phi2, n_it = power_iteration(A1, A2, F1, F2, S12)
print(k, n_it)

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