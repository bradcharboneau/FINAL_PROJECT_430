currently just solver for a bare square vacuum boundary, no water
mesh is decide mesh size and refinement
material props you can change sigmas and D's
solver just solves with the inputs from the other 2

Updated for November 20 check in:

The project is a 2D two-group diffusion solver  using cell centered finite difference and power iteration

To use the files you need pthon, numpy, scipy, and matplotlib

To run the program use the command python verify.py
to make changes to the run you want to do, edit n_asemblies at the top of verify and assembly_pitch in mesh to 
change the reactor size. to change refinement level edit the refinement array at the top of verify. if you want to 
use different sigmas
 for different materials edit the material dictionary at the top of material props, it only works for 2 groups and 
 only works for one type of material. 

verify.py produces verification_order.png when you run it

mesh has functions for defining the size of the reactor
material_props assigns the material values
solver does the finite volume and power iteration over the mesh
exact_answer gives the analytical solution
verify runs both the exact solution and the numerical method and compares the error and plots them

for the material properties i used L. A. Hageman & J. B. Yasinsky Nucl. Sci. Eng. 38, 8–32, 1969, Fig. 3, apparently 
this is the common benchmark example for 2 group diffusuion, found it on ans website

currently the solver is only a solver for a 2D square reactor with a single material and a vacuum boundary. I used 
dirichlet for the basic bare square comparison to verify the solver is working.  to make it actually work for my 
study theres gonna be some changes but the solver works on its own and is ready for the new inputs. the size of the 
reactor i chose is arbitrary, did not take it from the paper. the solver also still works at n = 64, i did a run but 
it took a minute so i went back to 32.  the changes im gonna need to make include:

1. making the mesh into the circle of sqaures I want
2. adding material dictionaries for water and the vacuum after it
3. making multiple FUEL material dictionaries for the multiple fuel zones
4. making atom fraction calcualtions that feed into the material dictonaries for fuel to actually use enrichment, 
for this one i used the predtermined values from the TWIGL benchmark but it should be easy to just place a function 
at the top of material props that spits values into the material dictionaries with enrichment as an input 
5. figure out how to do the zoning
6. solve for enrichment
7. add the water reflector
8. make the marshark boundary condition, not sure if i can just plug that into the else on line 44 of solver or not

#########################################################################
previous lines are done, now for the real read me

this repo is a 2D two-group diffusion solver (finite volume + power iteration)
for a circular 3-ring core in a water reflector with Marshak boundaries. Cross 
sections come from ENDF data, and enrichment zoning is tuned to minimize peaking
at k = 1.

need numpy, scipy, matplotlib run from main folder only

xs_data.py makes micro_xs.csv
material_props.py makes macro_xs.csv
verify.py makes verification_order.png and verification.csv
mesh.py makes ring_map.png

study.py makes k_vs_enrichment.png, peaking_vs_zoning.png, power_maps.png, and2 csvs
fun_cases.py makes fun_power_maps.png and fun_cases.csv
core_run.py makes flux_maps.png and core_convergence.csv

core_runs takes a while to run because it uses n = 64 and you have to close a plot in the middle of it

xs_data.py: reads ENDF xs csvs in xsdata and makes 2 group micro cross sections 
for them

material_props.py: material IDS, twigl values for verification, number densities from enrichment

mesh.py: builds the square mesh and the circular mesh with the water boundary and marshark BC

solver.py: builds finite volume matrices and power iteration for k and flux

exact_answer.py: analytical k ofr bare sqaure

verify.py: just checks bare sqaure for convergence

core_runs.py: runs the real core at critical uniform enrichment, plots fast and 
thermal flux, and does mesh convergence with a Richardson estimate

study.py: k vs uniform enrichment, then the zoning sweep (secant search to k = 1
for each pattern), the peaking vs zoning plot, and power maps of uniform vs best

fune_cases.py: just some fun enrichment zones 

references M. B. Chadwick et al., "ENDF/B-VII.1 Nuclear Data for Science and Technology: Cross Sections, Covariances, Fission Product Yields and Decay Data," Nuclear Data Sheets 112, 2887–2996 (2011).
Pointwise data retrieved from the National Nuclear Data Center (NNDC), Brookhaven National Laboratory, https://www.nndc.bnl.gov/endf/, accessed Dec. 7, 2026.

L. A. Hageman and J. B. Yasinsky, "Comparison of Alternating-Direction Time-Differencing Methods with Other Implicit Methods for the Solution of the Neutron Group-Diffusion Equations," Nucl. Sci. Eng. 38, 8–32 (1969).

J. R. Lamarsh and A. J. Baratta, Introduction to Nuclear Engineering, 3rd ed., Prentice Hall (2001).
J. R. Lamarsh, Introduction to Nuclear Reactor Theory, Addison-Wesley (1966).

E. Hellstrand, "Measurements of the Effective Resonance Integral in Uranium Metal and Oxide in Different Geometries," J. Appl. Phys. 28, 1493 (1957).

change assembly pitch in mesh to make bigger assemblies

in xs data change E_cut for splitting fast and thermal
E_max to change top range of the fast group

in solver you can change tolerances for the eigenvalue iterations in power_iteration

and you can change boundary conditions to zero or marhsark in solver as well

in verify you can change assembly number or refinement

in study you can change the thickness of the reflector, the radii of the rings, or add more rings, and refinement as well, eps_list changes the enrichments 
and a_list changes the zoning strength for the sweep

core_runs can change enrichments, reflectors and rings, and refinement level, i used 8