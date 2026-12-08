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
    return x2, k2, power, peaking, n_it


eps_list = np.linspace(0.005, 0.05, 10)
k_list = []
f = open("k_vs_enrichment.csv", "w")
f.write("enrichment_percent,k,peaking,iterations\n")
for eps in eps_list:
    k, power, peaking, n_it = solve_core([eps, eps, eps])
    k_list.append(k)
    print("eps =", round(eps, 4), "k =", round(k, 6), "peaking =", round(peaking, 4), "iters =", n_it)
    f.write(str(eps * 100) + "," + str(k) + "," + str(peaking) + "," + str(n_it) + "\n")
f.close()

plt.figure()
plt.plot(eps_list * 100, k_list, "o-")
plt.axhline(1.0, color="r", linestyle="--")
plt.xlabel("enrichment (wt% U-235)")
plt.ylabel("k")
plt.title("k vs uniform enrichment")
plt.grid(True)
plt.savefig("k_vs_enrichment.png", dpi=200)


a_list = [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3]
peaking_list = []
powers = []
f = open("zoning_sweep.csv", "w")
f.write("a,inner_percent,middle_percent,outer_percent,k,peaking,iterations\n")
for a in a_list:
    print("a =", a)
    ratios = [1 - a, 1.0, 1 + a]
    x, k, power, peaking, n_it = critical_search(ratios)
    enrichments = [x * r for r in ratios]
    peaking_list.append(peaking)
    powers.append(power)
    f.write(str(a) + "," + str(enrichments[0] * 100) + "," + str(enrichments[1] * 100) + ","
            + str(enrichments[2] * 100) + "," + str(k) + "," + str(peaking) + "," + str(n_it) + "\n")
f.close()

print()
print("a       peaking")
for i in range(len(a_list)):
    print(str(a_list[i]).ljust(8), round(peaking_list[i], 4))

best = 0
for i in range(len(a_list)):
    if peaking_list[i] < peaking_list[best]:
        best = i

plt.figure()
plt.plot(a_list, peaking_list, "o-")
plt.plot(a_list[best], peaking_list[best], "r*", markersize=15, label="best, a = " + str(a_list[best]))
plt.xlabel("zoning strength a   (ratios inner/middle/outer = 1-a / 1 / 1+a)")
plt.ylabel("power peaking factor")
plt.title("peaking factor vs zoning, all cores critical")
plt.grid(True)
plt.legend()
plt.savefig("peaking_vs_zoning.png", dpi=200)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, i in zip(axes, [0, best]):
    power_map = powers[i].copy()
    power_map[~fuel] = np.nan
    power_map = power_map.reshape(cell_map.shape)
    im = ax.imshow(power_map, vmin=0)
    ax.set_title("a = " + str(a_list[i]) + ", peaking = " + str(round(peaking_list[i], 3)))
    fig.colorbar(im, ax=ax, label="relative power")
plt.savefig("power_maps.png", dpi=200)
plt.show()
