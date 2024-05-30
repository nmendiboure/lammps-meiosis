def write(path, **kwargs):

    mode = kwargs['mode']
    lj_rcut = kwargs['lj_rcut']
    lj_sigma = kwargs['lj_sigma']
    lj_eps = kwargs['lj_epsilon']

    interactions = \
        f"""
# bond interaction between pair of atoms (spring)
# 1 : between atoms of a chromosome
# 2 : between atoms of homologous chromosomes beads
{'# 3 : between telomeres and a pole (during calibration)' if mode == 'bouquet' else ''}

# The harmonic bond style uses the potential E = K (r - r0)**2
# K  = energy/distance^2
# r0 = distance
bond_style harmonic
bond_coeff 1 100.0 1.0
bond_coeff 2 50.0 1.0
{'bond_coeff 3 1.0 1.0' if mode == 'bouquet'else ''}

### Define Lennard-Jones force
#  specify interaction potential
#  pairwise interaction via the Lennard-Jones potential with a cut-off at 2.5 lj-sigma

pair_style  lj/cut {lj_rcut}
pair_coeff * * {lj_eps} {lj_sigma} {lj_rcut}
pair_modify shift yes
special_bonds lj 0.0 1.0 1.0

### Define harmonic angle potential
angle_style harmonic
angle_coeff 1 5.0 180.0
    """

    with open(path, 'w') as f:
        f.write(interactions)
