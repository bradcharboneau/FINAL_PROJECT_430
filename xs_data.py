import numpy as np

E_THERMAL = 0.0253   
E_CUT = 0.625        
E_MAX = 2.0e7        
DELTA_U = np.log(E_MAX / E_CUT)   


MASS = {"U235": 235, "U238": 238, "H1": 1, "O16": 16}

FISSILE = ["U235", "U238"]


RHO_UO2 = 10.4       
R_PELLET = 0.41      
RI_EFF = 3.0 + 39.6 * np.sqrt(2 / (RHO_UO2 * R_PELLET))   

def load_xs(name):
    data = np.loadtxt("xsdata/" + name + ".txt", delimiter=",", skiprows=1)
    E = data[:, 0]
    sigma = data[:, 1]
    return E, sigma

def group_average(E, sigma):
    
    thermal = np.interp(E_THERMAL, E, sigma)

    
    fast_range = (E >= E_CUT) & (E <= E_MAX)
    u = np.log(E[fast_range])
    fast = np.trapezoid(sigma[fast_range], u) / (u[-1] - u[0])

    return fast, thermal

def group_xs(name):
    E, sigma = load_xs(name)
    return group_average(E, sigma)

def group_nu_fission(nuclide):
    E, sigma_f = load_xs(nuclide + "f")
    E_nu, nu = load_xs(nuclide + "nubar")
    nu_on_grid = np.interp(E, E_nu, nu)
    return group_average(E, nu_on_grid * sigma_f)

def xi(A):
    
    if A == 1:
        return 1.0
    alpha = ((A - 1) / (A + 1))**2
    return 1 + alpha * np.log(alpha) / (1 - alpha)

def micro_xs(nuclide):
    A = MASS[nuclide]
    sig_s = group_xs(nuclide + "el")
    sig_g = group_xs(nuclide + "nt")

    if nuclide in FISSILE:
        sig_f = group_xs(nuclide + "f")
        nu_sig_f = group_nu_fission(nuclide)
    else:
        sig_f = (0.0, 0.0)
        nu_sig_f = (0.0, 0.0)

    
    if nuclide == "U238":
        sig_g = (RI_EFF / DELTA_U, sig_g[1])

    
    sig_a = [sig_g[0] + sig_f[0], sig_g[1] + sig_f[1]]

    
    mu_bar = 2 / (3 * A)
    sig_tr = [sig_a[0] + (1 - mu_bar) * sig_s[0],
              sig_a[1] + (1 - mu_bar) * sig_s[1]]

    
    sig_s12 = xi(A) * sig_s[0] / DELTA_U

    return {
        "sig_tr": sig_tr,
        "sig_a": sig_a,
        "nu_sig_f": [nu_sig_f[0], nu_sig_f[1]],
        "sig_s12": sig_s12
    }

if __name__ == "__main__":
    f = open("micro_xs.csv", "w")
    f.write("nuclide,sig_tr_fast,sig_tr_thermal,sig_a_fast,sig_a_thermal,nu_sig_f_fast,nu_sig_f_thermal,sig_s12\n")
    for nuclide in ["U235", "U238", "H1", "O16"]:
        xs = micro_xs(nuclide)
        print(nuclide, xs)
        f.write(nuclide + "," + str(xs["sig_tr"][0]) + "," + str(xs["sig_tr"][1]) + ","
                + str(xs["sig_a"][0]) + "," + str(xs["sig_a"][1]) + ","
                + str(xs["nu_sig_f"][0]) + "," + str(xs["nu_sig_f"][1]) + "," + str(xs["sig_s12"]) + "\n")
    f.close()
