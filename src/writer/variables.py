
def write(
        path: str,
        n_atoms: int,
        n_seed: int,
        groups: str,
        **kwargs
):

    n_poly = kwargs["n_poly"]
    grav = kwargs["grav"]
    r_nuc = kwargs["radius"]
    dump_every = kwargs["dump_every"]
    n_loops = kwargs["n_loops"]
    loop_size = kwargs["loop_size"]
    rtm_proba = kwargs["rtm_proba"]
    rtm_mag = kwargs["rtm_mag"]
    r_min1 = kwargs["rmin1"]
    r_min2 = kwargs["rmin2"]
    kon1 = kwargs["kon1"]
    kon2 = kwargs["kon2"]
    koff = kwargs["koff"]

    variables = \
        f"""
# General parameters 
variable N_atoms equal  {n_atoms} #Number of atoms
variable N_poly equal  {n_poly} #Number of polymers or chromosomes
variable Grav equal {grav} #Gravity
variable R_nuc equal {r_nuc} #Nucleus radius

# Dump & loops parameters
variable Dump_every equal {dump_every} #Dump every Dump_every
variable Nloops equal {n_loops} #Number of loops
variable Loop_size equal {loop_size} #Loop size

# RTM parameters
variable RTM_proba equal {rtm_proba} #Probability of RTM
variable RTM_mag equal {rtm_mag} #RTM force magnitude

# Kinetic parameters
variable R_min1 equal {r_min1} #Minimum distance for kon1
variable R_min2 equal {r_min2} #Minimum distance for kon2
variable kon1 equal {kon1} #Rate of kon1
variable kon2 equal {kon2} #Rate of kon2
variable koff equal {koff} #Rate of koff
    """

    seeds = ""
    for i in range(1, n_seed + 1):
        seeds += f"""variable seed{i} equal floor(random(1,10000,${'{seed0}'}))\n"""

    with open(path, 'w') as f:
        f.write(variables)
        f.write("\n")
        f.write(groups)
        f.write("\n")
        f.write(seeds)
        f.close()
