def write(path, mode):
    interactions = \
        f"""
### Define harmonic spring potential 
# bond interaction between pair of atoms (spring)
# bonds type 1 : between atoms of a chromosome
# bonds type 2 : between atoms of homologous chromosomes pioneer bead (broken beads)
{'# bonds type 3 : between telomeres and a pole (during calibration)' if mode == 'bouquet' else ''}

# bond type | K(energy/distance^2) | distance (equilibrium bond length) (bond intra chromosomes)
bond_style harmonic
bond_coeff 1 100.0 1.0
bond_coeff 2 50.0 1.0
{'bond_coeff 3 50.0 1.0' if mode == 'bouquet' else ''}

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
