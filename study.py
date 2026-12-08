import matplotlib.pyplot as plt
import numpy as np
from mesh import make_circle_mesh, refine_mesh
from solver import build_matrices, power_iteration
from material_props import make_materials, FUEL

REFLECTOR = 4
RINGS = [2, 3, 4]
REFINEMENT = 8

assembly_map = make_circle_mesh(REFLECTOR, RINGS)
cell_map, h = refine_mesh(assembly_map, REFINEMENT)
fuel = (cell_map.flatten() >= FUEL)


def solve_core(enrichments):
    materials = make_materials(enrichments)
    A1, A2, F1, F2, S12 = build_matrices(cell_map, h, materials, bc="marshak")
    k, phi1, phi2, n_it = power_iteration(A1, A2, F1, F2, S12)
    power = F1 * phi1 + F2 * phi2
    power = power / power[fuel].mean()
    peaking = power[fuel].max()
    return k, power, peaking, n_it


def critical_search(ratios, x0=0.01, x1=0.015, tol=1e-5, max_iter=20):
    k0 = solve_core([x0 * r for r in ratios])[0]
    k1 = solve_core([x1 * r for r in ratios])[0]
    for it in range(max_iter):
        x2 = x1 - (k1 - 1) * (x1 - x0) / (k1 - k0)
        k2, power, peaking, n_it = solve_core([x2 * r for r in ratios])
        print("   secant", it + 1, "x =", round(x2, 6), "k =", round(k2, 7))
        if abs(k2 - 1) < tol:
            break
        x0, k0 = x1, k1
        x1, k1 = x2, k2
    return x2, k2, power, peaking


eps_list = np.linspace(0.005, 0.05, 10)
k_list = []
for eps in eps_list:
    k, power, peaking, n_it = solve_core([eps, eps, eps])
    k_list.append(k)
    print("eps =", round(eps, 4), "k =", round(k, 6), "peaking =", round(peaking, 4), "iters =", n_it)

plt.figure()
plt.plot(eps_list * 100, k_list, "o-")
plt.axhline(1.0, color="r", linestyle="--")
plt.xlabel("enrichment (wt% U-235)")
plt.ylabel("k")
plt.title("k vs uniform enrichment")
plt.grid(True)
plt.savefig("k_vs_enrichment.png", dpi=200)


patterns = {
    "uniform": [1.0, 1.0, 1.0],
    "slight low center": [0.95, 1.0, 1.05],
    "mild low center": [0.9, 1.0, 1.1],
    "low center": [0.8, 1.0, 1.2],
    "lower center": [0.6, 1.0, 1.4],
    "high center": [1.2, 1.0, 0.8],
}

results = {}
for name in patterns:
    print(name)
    x, k, power, peaking = critical_search(patterns[name])
    enrichments = [x * r for r in patterns[name]]
    results[name] = (enrichments, k, power, peaking)

print()
print("pattern          inner %   middle %   outer %   k           peaking")
for name in results:
    enrichments, k, power, peaking = results[name]
    print(name.ljust(16),
          str(round(enrichments[0] * 100, 4)).ljust(9),
          str(round(enrichments[1] * 100, 4)).ljust(10),
          str(round(enrichments[2] * 100, 4)).ljust(9),
          str(round(k, 7)).ljust(11),
          round(peaking, 4))

best = "uniform"
for name in results:
    if results[name][3] < results[best][3]:
        best = name

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, name in zip(axes, ["uniform", best]):
    power_map = results[name][2].copy()
    power_map[~fuel] = np.nan
    power_map = power_map.reshape(cell_map.shape)
    im = ax.imshow(power_map, vmin=0)
    ax.set_title(name + ", peaking = " + str(round(results[name][3], 3)))
    fig.colorbar(im, ax=ax, label="relative power")
plt.savefig("power_maps.png", dpi=200)
plt.show()
