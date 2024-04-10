import os
import random
import numpy as np
from os.path import join
from lammps import PyLammps, lammps

from polymer import radius, poly_sizes, n_poly


def get_bonds_state(filename: str) -> np.ndarray:
    bonds_list = []
    with open(filename, 'r') as file:
        lines = file.readlines()
        in_bonds_section = False
        blank_line_count = 0
        for line in lines:
            if 'Bonds' in line:
                in_bonds_section = True
                continue
            if in_bonds_section:
                if line.strip() == '':
                    blank_line_count += 1
                    if blank_line_count == 2:
                        break
                    else:
                        continue
                bond_data = [int(ll) for ll in line.strip().split()]
                bonds_list.append(bond_data)

    bonds_array = np.array(bonds_list, dtype=np.int32)
    return bonds_array


def compute_rtm(n_chr: int, mag: int | float, prob: int | float):
    fixid = 1
    poly = 1
    for i in range(n_chr):
        end = 1
        for j in range(2):
            y = random.random()
            yy = 1 if y < prob else 0
            if yy == 0:
                continue
            dir_vector = np.random.uniform(-1, 1, 3)
            norm_factor = np.linalg.norm(dir_vector)
            dir_normalized = dir_vector / norm_factor
            force = mag * dir_normalized

            L.fix(f"freeze{fixid} poly1end1 addforce {force[0]} {force[1]} {force[2]}")
            end += 1
            fixid += 1
        poly += 1


if __name__ == "__main__":
    pioneer_proba = 0.85
    zipping_proba = 0.95
    rtm_proba = 0.25
    rtm_mag = 7.5
    n_loops = 2000
    loop_size = 2000
    dump_every = 500
    simname = "meiosis"

    """    
    ########################
    ##### ENVIRONMENT ######
    ########################
    """

    cwd = os.getcwd()
    lmp_dir = join(cwd, "lammps")
    random.seed(42)
    np.random.seed(42)

    num_threads = 14
    os.environ["OMP_NUM_THREADS"] = str(num_threads)

    lmp = lammps(cmdargs=["-sf", "omp"])
    L = PyLammps(ptr=lmp)

    """    
    ########################
    #### INITIALIZATION ####
    ########################
    """
    L.log(join(lmp_dir, f"log.full.{simname}.lammps"))

    L.read_restart(join(lmp_dir, f"{simname}.eq"))
    # Setting variables
    seed0 = 1999
    L.variable(f"seed0 equal {seed0}")
    L.variable(f"simname index {simname}")
    L.include(join(lmp_dir, "variables.txt"))

    if os.path.exists(join(lmp_dir, f"full.{simname}.traj.cfg")):
        os.remove(join(lmp_dir, f"full.{simname}.traj.cfg"))
    if os.path.exists(join(lmp_dir, "bond_list.txt")):
        os.remove(join(lmp_dir, "bond_list.txt"))

    L.neighbor("5 bin")
    L.neigh_modify("every 2 delay 10 check yes page 100000")
    L.comm_modify("cutoff 6.5")

    L.fix(f"wallsphere all indent 100.0 sphere 0.0 0.0 0.0 {radius} side in")
    L.thermo_style("custom step temp")
    L.thermo("100000")
    L.timestep(0.01)

    L.velocity("nottelo create 1.0 ${seed3}")
    L.fix(f"step telo nve/manifold/rattle 1e-4 100 sphere {radius}")
    L.fix("tempa nottelo langevin 1.0 1.0 .1 ${seed2} gjf no")
    L.fix("temp telo langevin 1.0 1.0 .1 ${seed6} gjf no")
    L.fix("1 nottelo nve/limit .25")

    """    
    ########################
    ####### COMPUTE ########
    ########################
    """

    L.compute("csym all centro/atom fcc")
    L.compute("peratom all pe/atom")
    L.compute("blist all property/local btype batom1 batom2 ")

    """    
    ########################
    ### PIONEER CONTACTS ###
    ########################
    """

    inc = 5  # increment
    n_pairs = n_poly // 2
    for p in range(1, n_pairs + 1):
        polysize = poly_sizes[(p-1)*2]
        i = 1
        while i <= polysize:
            if i == 2:
                L.fix(f"{p}00{i} Pair{p} bond/create 10 {i} {i} 1 2 prob {pioneer_proba} {random.randint(1, 10000)}")
            elif i % inc == 0:
                L.fix(f"{p}00{i} Pair{p} bond/create 10 {i} {i} 1 2 prob {pioneer_proba} {random.randint(1, 10000)}")
            elif i == polysize - 1:
                L.fix(f"{p}00{i} Pair{p} bond/create 10 {i} {i} 1 2 prob {pioneer_proba} {random.randint(1, 10000)}")
                break
            i += 1

    L.fix(f"120 all bond/break 10 2 .1 prob .0000125 {seed0}")
    L.fix("130 telo gravity ${Grav} spherical 0.0 -180")
    L.fix("140 telo viscous 25")

    """    
    ########################
    ####### DUMPING ########
    ########################
    """

    L.dump(f"""9901 all local {dump_every} {join(lmp_dir, "bond_list.txt")} index c_blist[1] c_blist[2] c_blist[3]""")
    L.dump_modify("9901 append yes")

    L.dump(f"""9902 all custom {dump_every} {join(lmp_dir, f"full.{simname}.traj.cfg")} id mass type xs ys zs mol """)
    L.dump_modify("9902 append yes")

    L.run(1000)

    """    
    ########################
    ####### MAIN LOOP ######
    ########################
    """

    previous_fix = {}
    for iloop in range(n_loops):
        # RTMs
        compute_rtm(n_poly, rtm_mag, rtm_proba)
        # Run
        L.run(loop_size)
