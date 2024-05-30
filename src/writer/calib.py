def write(
        path,
        config,
        variables,
        interactions,
        **kwargs
):

    T = kwargs["temperature"]
    simname = kwargs["simname"]
    seed0 = kwargs["seed"]
    mode = kwargs["mode"]

    calib = \
        f"""
### Initialization
#### initial conditions

variable pname string "polymer" # prefix name pf simulation
variable init index {config} # initial configuration of polymers
variable seed0 equal {seed0} # random seed
variable simname index {simname} # give a random identifier to the simulation's name

# clear
shell test -e log.calib.{simname}.lammps && rm log.calib.{simname}.lammps
shell test -e {simname}.eq && rm {simname}.eq
shell test -e calib.{simname}.traj.cfg && rm calib.{simname}.traj.cfg

lattice         fcc 4 # face-centered cubic lattice with a lattice constant=4, correspond to x=y=z=1
boundary	    f f f  # box fixed (f) in all three directions
atom_style	    molecular # system of individual molecules
units           lj
log 		    log.calib.{simname}.lammps # close the current LAMMPS log file, open the new file named ...txt
read_data	    {config} extra/special/per/atom 100 extra/bond/per/atom 1000  # read data file fname

# import variables and groups
include {variables}

#  specify parameters for neighbor list 
#  rnbr = rcut + skin
#  skin = extra distance beyond force cutoff (distance units)
neighbor   	{kwargs["neighbor"]} bin

# update neighbor list every 2 timespace
# delay = minimum amount of time before rebuilt neighbor list 
# check yes : only build if at least one atom has moved half the skin distance or more
# page : number of pairs stored in a single neighbor page
neigh_modify 	every 2 delay 10 check yes page 100000 

# sets parameters that affect the inter-processor communication of 
# atom information that occurs each timestep as coordinates and other properties
# cutoff : cutoff distance for communication between processors (system units)
comm_modify cutoff {kwargs["inter_comm"]}


# import defined interactions (bonds, pairs, angles):
include {interactions}

# File with atom positions
dump 9901 all custom ${{Dump_every}} calib.{simname}.traj.cfg id mass type x y z mol
dump_modify 9901 append yes

# Insert an spherical indenter within a simulation box. 
# The indenter repels all atoms in the group that touch it
# so it can be used as a constraining wall 
# K = force constant for indenter surface (force/distance^2 units)
# x, y, z = position of center of indenter (distance units)
# R = sphere radius of indenter (distance units)
# side in = the indenter acts on particles inside the sphere
fix wallsphere all indent 100.0 sphere 0.0 0.0 0.0 ${{R_nuc}} side in


#  specify initial velocity of atoms
#  group = all
#  reduced temperature is T = 1.0 = lj-eps/kb 
#  seed for random number generator
#  distribution is gaussian (e.g. Maxwell-Boltzmann)
velocity    all create {T} ${{seed1}} dist gaussian


#  specify thermodynamic properties to be output
#  pe = potential energy
#  ke = kinetic energy
#  etotal = pe + ke
#  temp = temperature
#  press = pressure
#  density = number density
#  output every thousand steps
#  norm = normalize by # of atoms (yes or no)
thermo_style 	custom step pe ke etotal temp press density
thermo          100000
thermo_modify 	norm no

#  define time step
timestep	0.001

# Step 1
# run few steps in the NVE ensemble
# limit xmax = maximum distance an atom can move in one timestep (distance units)
# (this equilibrates positions)
fix     1 nottelo 	langevin {T} {T} 0.1 ${{seed2}} gjf no
fix     2 telo 		langevin {T} {T} 0.1 ${{seed3}} gjf no
fix	    3 nottelo 	nve/limit 0.05
run     500000


# Step 2
# Constrain telo movement on sphere's surface
fix 	step telo 	nve/manifold/rattle 1e-4 100 sphere ${{R_nuc}}
run 	500000
"""

    if mode == "bouquet":
        calib += \
            f"""
# Step 3
# remove the pole body that constrains the telomeres in a 
# bouquet configuration

unfix   3
fix		3 nottelo nve/limit 0.5
delete_bonds all bond 3 remove
delete_atoms group pole
run     100000
"""

    calib += \
        f"""
# Write a restart file to save the equilibrated state of the system.
# The filename includes "_after_eq" as part of the name.
write_restart {simname}.eq
    """

    with open(path, 'w') as f:
        f.write(calib)
        f.close()
