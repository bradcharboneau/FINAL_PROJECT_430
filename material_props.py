from xs_data import micro_xs

VACUUM = 0
WATER = 1
FUEL = 2
#fuel properties, im just using pre determined 2 group values right now for the solver verification, ill add the enrichment function later
# used values from L. A. Hageman & J. B. Yasinsky Nucl. Sci. Eng. 38, 8–32, 1969, Fig. 3, apparently this is the common benchmark example for 2 group diffusuion, found it on ans website
seed_props = {
    "D": [1.4, 0.4],
    "sig_a": [0.01, 0.15],
    "sig_s12": 0.01,
    "nu_sig_f": [0.00765703, 0.218772]
}
water_props = {
    "D": [1.625, .275 ],
    "sig_a": [.000365, .01083],
    "sig_s12": .03797,
    "nu_sig_f": [0, 0]
}
materials = {WATER: water_props, 2: seed_props, 3: seed_props, 4: seed_props}

N_A = 0.6022
RHO_UO2 = 10.4
RHO_H2O = 1.0
F_FUEL = 0.3

MICRO = {}
for nuclide in ["U235", "U238", "H1", "O16"]:
    MICRO[nuclide] = micro_xs(nuclide)

def water_densities():
    N_H2O = RHO_H2O * N_A / 18.015
    return {"H1": 2 * N_H2O, "O16": N_H2O}

def fuel_densities(eps):
    M_U = eps * 235.04 + (1 - eps) * 238.05
    N_UO2 = RHO_UO2 * N_A / (M_U + 2 * 16.00)
    N_water = water_densities()
    return {
        "U235": F_FUEL * eps * N_UO2,
        "U238": F_FUEL * (1 - eps) * N_UO2,
        "O16": F_FUEL * 2 * N_UO2 + (1 - F_FUEL) * N_water["O16"],
        "H1": (1 - F_FUEL) * N_water["H1"]
    }

def macro_xs(N):
    sig_tr = [0.0, 0.0]
    sig_a = [0.0, 0.0]
    nu_sig_f = [0.0, 0.0]
    sig_s12 = 0.0
    for nuclide in N:
        for g in range(2):
            sig_tr[g] += N[nuclide] * MICRO[nuclide]["sig_tr"][g]
            sig_a[g] += N[nuclide] * MICRO[nuclide]["sig_a"][g]
            nu_sig_f[g] += N[nuclide] * MICRO[nuclide]["nu_sig_f"][g]
        sig_s12 += N[nuclide] * MICRO[nuclide]["sig_s12"]
    D = [1 / (3 * sig_tr[0]), 1 / (3 * sig_tr[1])]
    return {"D": D, "sig_a": sig_a, "sig_s12": sig_s12, "nu_sig_f": nu_sig_f}

def make_materials(enrichments):
    materials = {WATER: macro_xs(water_densities())}
    for ring in range(len(enrichments)):
        materials[FUEL + ring] = macro_xs(fuel_densities(enrichments[ring]))
    return materials

if __name__ == "__main__":
    f = open("macro_xs.csv", "w")
    f.write("material,D_fast,D_thermal,sig_a_fast,sig_a_thermal,nu_sig_f_fast,nu_sig_f_thermal,sig_s12,k_inf\n")
    w = macro_xs(water_densities())
    f.write("water," + str(w["D"][0]) + "," + str(w["D"][1]) + "," + str(w["sig_a"][0]) + "," + str(w["sig_a"][1])
            + ",0,0," + str(w["sig_s12"]) + ",0\n")
    for eps in [0.01, 0.02, 0.03, 0.04, 0.05]:
        m = macro_xs(fuel_densities(eps))
        R1 = m["sig_a"][0] + m["sig_s12"]
        k_inf = m["nu_sig_f"][0] / R1 + m["nu_sig_f"][1] * m["sig_s12"] / (R1 * m["sig_a"][1])
        print(eps, k_inf)
        f.write("fuel " + str(eps * 100) + "%," + str(m["D"][0]) + "," + str(m["D"][1]) + ","
                + str(m["sig_a"][0]) + "," + str(m["sig_a"][1]) + ","
                + str(m["nu_sig_f"][0]) + "," + str(m["nu_sig_f"][1]) + ","
                + str(m["sig_s12"]) + "," + str(k_inf) + "\n")
    f.close()
