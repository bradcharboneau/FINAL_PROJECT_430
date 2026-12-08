import numpy as np
#cell ids
from material_props import VACUUM, WATER, FUEL

#other constants
ASSEMBLY_PITCH = 21

#square mesh
def make_square_mesh(n_assemblies):
    assembly_map = np.full((n_assemblies, n_assemblies), FUEL)
    return assembly_map
#mesh refinement and make h
def refine_mesh(assembly_map, n):
    cell_map = np.repeat(assembly_map, n, axis=0)
    cell_map = np.repeat(cell_map, n, axis = 1)
    h = ASSEMBLY_PITCH / n
    return cell_map, h


def make_circle_mesh(reflector, ring_radii = [2,3,4]):
    core_radius = ring_radii[-1]
    n_grid = 2 * core_radius + 2 * reflector
    assembly_map = np.full((n_grid, n_grid), WATER)
    center = n_grid / 2
    for i in range(n_grid):
        for j in range(n_grid):
            x = j + 0.5 - center
            y = i + 0.5 - center
            r = np.sqrt(x**2 + y**2)
            for ring, r_ring in enumerate(ring_radii):
                if r <= r_ring:
                    assembly_map[i, j] = FUEL + ring
                    break
    return assembly_map
if __name__ == "__main__":
    import matplotlib.pyplot as plt

    assembly_map = make_circle_mesh(4, [2,3,4])
    print(assembly_map)
    print("fuel assemblies:", np.sum(assembly_map >= FUEL))

    size = assembly_map.shape[0] * ASSEMBLY_PITCH
    plt.imshow(assembly_map, extent=[0, size, size, 0])
    plt.colorbar(label="material ID")
    plt.title("core map: 1 = water, 2/3/4 = inner/middle/outer ring")
    plt.xlabel("x (cm)")
    plt.ylabel("y (cm)")
    plt.savefig("ring_map.png", dpi=200)
    plt.show()
