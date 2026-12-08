import matplotlib.pyplot as plt
import numpy as np
from mesh import make_circle_mesh, refine_mesh
from solver import build_matrices, power_iteration
from material_props import make_materials, FUEL, WATER

REFINEMENT = 8


def solve_case(assembly_map, materials):
    cell_map, h = refine_mesh(assembly_map, REFINEMENT)
    A1, A2, F1, F2, S12 = build_matrices(cell_map, h, materials, bc="marshak")
    k, phi1, phi2, n_it = power_iteration(A1, A2, F1, F2, S12)
    fuel = (cell_map.flatten() >= FUEL)
    power = F1 * phi1 + F2 * phi2
    power = power / power[fuel].mean()
    peaking = power[fuel].max()
    return k, peaking, n_it, power, cell_map


base = make_circle_mesh(4, [2, 3, 4])

checker = base.copy()
for i in range(checker.shape[0]):
    for j in range(checker.shape[1]):
        if checker[i, j] >= FUEL:
            checker[i, j] = FUEL + (i + j) % 2

trap = base.copy()
trap[base == FUEL] = WATER

cases = [
    ("natural U (0.711%)", base, make_materials([0.00711, 0.00711, 0.00711])),
    ("20% uniform", base, make_materials([0.20, 0.20, 0.20])),
    ("93% uniform", base, make_materials([0.93, 0.93, 0.93])),
    ("20% center, natural edge", base, make_materials([0.20, 0.03, 0.00711])),
    ("natural center, 20% edge", base, make_materials([0.00711, 0.03, 0.20])),
    ("checkerboard natural / 20%", checker, make_materials([0.00711, 0.20])),
    ("flux trap, 3% fuel", trap, make_materials([0.03, 0.03, 0.03])),
    ("flux trap, 20% fuel", trap, make_materials([0.20, 0.20, 0.20])),
]

results = []
f = open("fun_cases.csv", "w")
f.write("case,k,peaking,iterations\n")
for name, assembly_map, materials in cases:
    k, peaking, n_it, power, cell_map = solve_case(assembly_map, materials)
    results.append((name, k, peaking, n_it, power, cell_map))
    print(name.ljust(28), "k =", round(k, 4), "  peaking =", round(peaking, 3), "  iters =", n_it)
    f.write(name + "," + str(k) + "," + str(peaking) + "," + str(n_it) + "\n")
f.close()

plot_names = ["20% uniform", "natural center, 20% edge", "checkerboard natural / 20%",
              "flux trap, 20% fuel", "20% center, natural edge", "flux trap, 3% fuel"]

fig, axes = plt.subplots(2, 3, figsize=(15, 9))
ax_index = 0
for name, k, peaking, n_it, power, cell_map in results:
    if name in plot_names:
        ax = axes.flat[ax_index]
        power_map = power.copy()
        power_map[cell_map.flatten() < FUEL] = np.nan
        im = ax.imshow(power_map.reshape(cell_map.shape), vmin=0)
        ax.set_title(name + "\nk = " + str(round(k, 3)) + ", peaking = " + str(round(peaking, 2)))
        ax.set_xticks([])
        ax.set_yticks([])
        fig.colorbar(im, ax=ax, fraction=0.046)
        ax_index += 1
plt.tight_layout()
plt.savefig("fun_power_maps.png", dpi=200)
plt.show()
