import os
import random


def write(
        lmp_dir: str,
        variables: str,
        **kwargs
):
    in_path = f"{lmp_dir}/simu.in"
    simname = kwargs["simname"]
    seed0 = kwargs["seed"]
    n_poly = kwargs["n_poly"]
    poly_sizes = kwargs["poly_sizes"]
    T = kwargs["temperature"]

    log_path = os.path.join(lmp_dir, f"log.full.{simname}.lammps")
    cfg_path = os.path.join(lmp_dir, f"full.{simname}.traj.cfg")
    blist_path = os.path.join(lmp_dir, "full_bonds_list.txt")
    flist_path = os.path.join(lmp_dir, "full_forces_list.txt")

    lmp = \
        f"""

########################
#### INITIALIZATION ####
########################

# clear
shell test -e {log_path} && rm {log_path}
shell test -e {cfg_path} && rm {cfg_path}
shell test -e {blist_path} && rm {blist_path}
shell test -e {flist_path} && rm {flist_path}

log {lmp_dir}/log.full.{simname}.lammps
read_restart {lmp_dir}/{simname}.eq
variable seed0 equal {seed0}
variable simname index {simname}
include {lmp_dir}/{variables}

neighbor            {kwargs["neighbor"]} bin
neigh_modify every  2 delay 10 check yes page 100000
comm_modify cutoff  {kwargs["inter_comm"]}

fix wallsphere all indent 100.0 sphere 0.0 0.0 0.0 ${{R_nuc}} side in
thermo_style 	custom step pe ke etotal temp press density
thermo          100000
thermo_modify 	norm no
timestep    0.001

velocity all create {T} ${{seed3}} dist gaussian
fix step telo nve/manifold/rattle 1e-4 100 sphere ${{R_nuc}}
fix     1 nottelo langevin  {T} {T} .1 ${{seed2}} gjf no
fix     2 telo langevin     {T} {T} .1 ${{seed6}} gjf no
fix     3 nottelo nve/limit 0.25

########################
####### COMPUTE ########
########################

compute blist all property/local btype batom1 batom2
compute flist all property/atom fx fy fz

########################
### PIONEER CONTACTS ###
########################
\n
"""

    kon1_idx_inc = 5
    n_pairs = n_poly // 2
    for p in range(1, n_pairs + 1):
        polysize = poly_sizes[(p - 1) * 2]
        i = 1
        while i <= polysize:
            if i % kon1_idx_inc == 0:
                lmp += f"fix {p}00{i} Pair{p} bond/create 10 {i} {i} ${{R_min1}} 2 prob ${{kon1}} {random.randint(1, 10000)} \n"
            else:
                lmp += f"fix {p}00{i} Pair{p} bond/create 10 {i} {i} ${{R_min2}} 2 prob ${{kon2}} {random.randint(1, 10000)} \n"
            i += 1

    lmp += f"fix 120 all bond/break 10 2 .1 prob ${{koff}} {seed0}\n"
    lmp += f"fix 130 telo gravity ${{Grav}} spherical 0.0 -180 \n"
    lmp += f"fix 140 telo viscous 25 \n"

    lmp += f"""

########################
####### DUMPING ########
########################


dump 9901 all custom ${{Dump_every}} {cfg_path} id mass type xs ys zs mol
dump_modify 9901 append yes

dump 9902 all local ${{Dump_every}} {blist_path} index c_blist[1] c_blist[2] c_blist[3]
dump_modify 9902 append yes

dump 9903 all custom ${{Dump_every}} {flist_path} id c_flist[1] c_flist[2] c_flist[3]
dump_modify 9903 append yes


# initial run
run 1000

###########################
####### MAIN LOOP  ########
###########################

label MAIN_LOOP
variable iloop loop ${{Nloops}}


##################
##### RTMs  ######
##################

variable fixid equal 1
variable poly equal 1
label N_POLY_LOOP
variable i loop ${{N_poly}}
variable end equal 1

label TELO_POLY_LOOP
variable j loop 2
variable y equal random(0,1,${{seed0}})
variable yy equal 0
if "${{y}} < ${{RTM_proba}}" then "variable yy equal 1"
if "${{yy}} == 0" then "jump SELF INCREMENT_VARS"

variable dir_x equal random(-1,1,${{seed0}})
variable dir_y equal random(-1,1,${{seed0}})
variable dir_z equal random(-1,1,${{seed0}})
variable norm_factor equal sqrt(${{dir_x}}^2+${{dir_y}}^2+${{dir_z}}^2)
variable dir_x_norm equal ${{dir_x}}/${{norm_factor}}
variable dir_y_norm equal ${{dir_y}}/${{norm_factor}}
variable dir_z_norm equal ${{dir_z}}/${{norm_factor}}
variable force_x equal ${{RTM_mag}}*${{dir_x_norm}}
variable force_y equal ${{RTM_mag}}*${{dir_y_norm}}
variable force_z equal ${{RTM_mag}}*${{dir_z_norm}}

fix freeze${{fixid}} poly${{poly}}end${{end}} addforce ${{force_x}} ${{force_y}} ${{force_z}}

label INCREMENT_VARS
variable end equal ${{end}}+1
variable fixid equal ${{fixid}}+1
next j
jump SELF TELO_POLY_LOOP

variable poly equal ${{poly}}+1
next i
jump SELF N_POLY_LOOP
run ${{Loop_size}}
next iloop
jump SELF MAIN_LOOP
"""

    with open(in_path, 'w') as f:
        f.write(lmp)
        f.close()




