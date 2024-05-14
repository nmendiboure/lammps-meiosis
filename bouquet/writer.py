def write_interactions(path):
    interactions = \
        """
### Define harmonic spring potential 
# bond interaction between pair of atoms (spring)
# bonds type 1 : between atoms of a chromosome
# bonds type 2 : between atoms of homologous chromosomes pioneer bead (broken beads)
# bonds type 3 : between telomeres and a pole (during calibration)


# bond type | K(energy/distance^2) | distance (equilibrium bond length) (bond intra chromosomes)
bond_style harmonic
bond_coeff 1 100.0 1.0
bond_coeff 2 50.0 1.0
bond_coeff 3 50.0 1.0

### Define Lennard-Jones force
pair_style lj/cut 1.1225
pair_modify shift yes
pair_coeff * * 1.0 1.0 1.1225
special_bonds lj 0.0 1.0 1.0

### Define harmonic angle potential
angle_style harmonic
angle_coeff 1 5.0 180.0
    """

    with open(path, 'w') as f:
        f.write(interactions)


def write_variables(path, n, r, s, groups):
    variables = \
        f"""
# parameters 
variable N_atoms equal  {n} #Number of atoms
variable R_nuc equal  {r} #Nuclear radius
variable RTM_mag equal  7.5 #Rapid Telomere Movement force magnitude
variable Nloops equal  1000 #Number of iterations of the loop
variable Loop_size equal  2000 #RTM persistence time
variable Dump_every equal  1000 #Every Dump_every write the visualisation file
variable Grav equal 0.0
    """

    seeds = ""
    for i in range(1, s + 1):
        seeds += f"""variable seed{i} equal floor(random(1,10000,${'{seed0}'}))\n"""

    with open(path, 'w') as f:
        f.write(variables)
        f.write("\n")
        f.write(groups)
        f.write("\n")
        f.write(seeds)
        f.close()


def write_calib(path, seed0, simname, config, variables, interactions):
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

lattice fcc 4 # face-centered cubic lattice with a lattice constant=4, correspond to x=y=z=1
boundary	f f f  # box fixed (f) in all three directions
atom_style	molecular # system of individual molecules
units       lj
log 		log.calib.{simname}.lammps # close the current LAMMPS log file, open the new file named ...txt
read_data	{config} extra/special/per/atom 100 extra/bond/per/atom 1000  # read data file fname

# import variables and groups
include {variables}

neighbor 5 bin #cutoff = 5 futher than LJ cutoff (1.1224620483+5)
neigh_modify every 2 delay 10 check yes page 100000 #update neighbor list every 2 timespace, delay = minimum amount of time before rebuilt neighbor list (delay building neighbor lists until this many steps since last build)
# check yes : only build if at least one atom has moved half the skin distance or more
# page : number of pairs stored in a single neighbor page
comm_modify cutoff 6.5 #specify how the simulation domain is decomposed across multiple processors and how data is exchanged between processors during the simulation
# atoms within a distance of 6.5 units from the boundary of a processor's subdomain will be communicated directly with neighboring processors, while atoms further away will be communicated indirectly via the MPI library
# smaller cutoff distance will lead to more accurate results but slower simulations, while a larger cutoff distance will lead to faster simulations but potentially less accurate results.


# import defined interactions (bonds, pairs, angles):
include {interactions}

compute csym all centro/atom fcc
#compute local symmetry parameter for each atom
#compute for each atom and store in the array csym
#fcc cristal structure
#centro/atom : computes a local symmetry parameter for each atom in the simulation based on its neighbors
#The parameter is calculated by comparing the atom's local environment to a set of reference environments, which are generated from the ideal structure
compute peratom all pe/atom #potential energy per atom in the system
#values stored in peratom array


# Define how thermodynamic data is output in the simulation.
# "thermo_style custom" specifies a custom format and content for output.
# "step" indicates that the simulation timestep will be included in the output.
# "temp" indicates that the temperature of the system will be included.
# thermo : Set the frequency at which thermodynamic data is generated (every 100,000 timesteps).
# timestep : Set the timestep for the simulation to 0.01 (time increment for each step).
thermo_style	custom step temp
thermo          100000
timestep	0.01

# File with atom positions
dump 1111 all custom ${{Dump_every}} calib.{simname}.traj.cfg id mass type x y z mol
dump_modify 1111 append yes

#########################################
############# Equilibration #############
#########################################

# specify initial velocities of beads
# create : initial velocities randomly generated based on a specified temperature (1.0) and a random seed
velocity 	nottelo create 1.0 ${{seed1}}

## Step 1:
# At this stage, the maximum distance each node can move in a single timestep is capped to 1/10 the size of the node.
# Apply Langevin dynamics to all atoms to simulate thermal motion.
# "fix 1" is the identifier for this fix.
# Langevin parameters: (1.0 = damping time, 1.0 = initial temperature, 0.1 = final temperature, ${{seed}} = random seed).
# "gjf" Gaussian jitter used to generate random numbers for Langevin forces.
fix     tempa nottelo langevin 1.0 1.0 0.1 ${{seed2}} gjf no
fix     temp telo langevin 1.0 1.0 .1 ${{seed3}} gjf no

# ###############
### Step 1 ###
###############
# pre-equilibration to avoid beads overlapping
# to equilibriate wall effect
# need to fix at the beginning a very strong interaction between telo/wall
# with strong attraction (lj epsilon) and low repulsion (lj sigma)
region mySphere sphere 0.0 0.0 0.0 ${{R_nuc}} side in
fix wall1 nottelo wall/region mySphere lj126  1.0 0.5 1.1224
fix wall2 telo wall/region mySphere  lj93  10e4 0.1 6
# Perform constant NVE updates of position and velocity
# 0.0005 : maximum distance atom can move in 1 timestep
fix		2 allbutpole nve/limit 0.0005
run     100000

###############
### Step 2 ###
###############
unfix 2
unfix wall1
unfix wall2
fix		2 all nve/limit 0.0005
# Define a spherical region representing the nucleus.
# "fix wallsphere" confines all atoms within this sphere at the origin (0,0,0) with a radius of ${{R_nuc}}.
# "indent" represents the strength of the interaction with the wall (repulsion).
# "side in" specifies that the wall is inside the simulation box, confining atoms within the sphere.
fix wallsphere all indent 100.0 sphere 0.0 0.0 0.0 ${{R_nuc}} side in

# Add Constrain algorithm for telomeres : nve/manifold/rattle Velocity-Verlet
# keep ends of chromosomes confined to the nuclear surface
# apply to atoms that are located on the surface of sphere with radius R_nuc
# 100 : maximum number of iterations that will be used by constraint algorithm  to enforce constraints on the bond lengths between atoms
# 1e-4 : tolerance to which Newton iteration must converge
fix     step telo nve/manifold/rattle 1e-4 100 sphere ${{R_nuc}}
fix		2 nottelo nve/limit 0.005
run     100000

###############
### Step 3 ###
###############
unfix   2
fix		2 nottelo nve/limit 0.5
run     200000


###############
### Step 4 ###
###############
unfix   2
fix		2 nottelo nve/limit 10
run     400000


###############
### Step 4 ###
###############
# remove the pole body that constrains the telomeres in a 
# bouquet configuration

unfix   2
fix		2 nottelo nve/limit 0.5
delete_bonds all bond 3 remove
delete_atoms group pole
run     10000


# Write a restart file to save the equilibrated state of the system.
# The filename includes "_after_eq" as part of the name.
write_restart {simname}.eq
    """

    with open(path, 'w') as f:
        f.write(calib)
        f.close()


def write_config(
        path, box_factor, radius, poly_sizes, n_atoms, n_bonds, n_angles,
        ntype_atoms, ntype_bonds, ntype_angles, atoms, bonds, angles
):

    with open(path, 'w') as f:
        f.write("\n")
        f.write("%8i     atoms\n" % n_atoms)
        f.write("%8i     bonds\n" % n_bonds)
        f.write("%8i     angles\n" % n_angles)
        f.write("%8i     dihedrals\n" % 0)

        f.write("""
                 %i     atom types
                 %i     bond types
                 %i     angle types
                 0     dihedral types""" % (ntype_atoms, ntype_bonds, ntype_angles))

        f.write("""         
            %8.1f   %8.1f xlo xhi         
            %8.1f   %8.1f ylo yhi
            %8.1f   %8.1f zlo zhi""" % (-radius * box_factor, radius * box_factor,
                                        -radius * box_factor, radius * box_factor,
                                        -radius * box_factor, radius * box_factor))

        f.write("\nMasses\n\n")
        masses = {"%i" % i: 1 for i in range(1, ntype_atoms + 1)}
        f.write("\n".join(["         %i          %.2f" % (i, masses["%i" % i]) for i in range(1, ntype_atoms + 1)]))

        f.write("\nAtoms\n\n%s\n" % ("".join(atoms)))
        f.write("Bonds\n\n%s\n" % ("".join(bonds)))
        f.write("Angles\n\n%s\n" % ("".join(angles)))
        f.close()
