import random
import numpy as np
import plotly.graph_objects as go

pi = np.pi
seed = 42
np.random.seed(seed)
random.seed(seed)

radius = 12.0
box_factor = 1.1
n_poly = 6
poly_sizes = [24, 24, 36, 36, 48, 48]
ntype_bonds = 2
ntype_angles = 2

interactions = \
    """
### Define harmonic spring potential 
# bond interaction between pair of atoms (spring)
# bonds type 1 : between atoms of a chromosome
# bonds type 2 : between atoms of homologous chromosomes pioneer bead (broken beads)


# bond type | K(energy/distance^2) | distance (equilibrium bond length) (bond intra chromosomes)
bond_style harmonic
bond_coeff 1 100.0 1.0
bond_coeff 2 50.0 1.0

### Define Lennard-Jones force
pair_style lj/cut 1.1225
pair_modify shift yes
pair_coeff * * 1.0 1.0 1.1225
special_bonds lj 0.0 1.0 1.0

### Define harmonic angle potential
angle_style harmonic
angle_coeff 1 5.0 160.0
"""

variables = \
    f"""
# parameters 
variable N_atoms equal  {400} #Number of atoms
variable R_nuc equal  {radius} #Nuclear radius
variable RTM_mag equal  7.5 #Rapid Telomere Movement force magnitude
variable Nloops equal  1000 #Number of iterations of the loop
variable Loop_size equal  2000 #RTM persistence time
variable Dump_every equal  1000 #Every Dump_every write the visualisation file
variable Grav equal 0.0
"""


def random_point_on_sphere(radius):
    theta = np.random.uniform(0, 2 * np.pi)
    phi = np.arccos(1 - 2 * np.random.uniform())
    x = radius * np.sin(phi) * np.cos(theta)
    y = radius * np.sin(phi) * np.sin(theta)
    z = radius * np.cos(phi)
    return np.array([x, y, z])


def interpolate_points(start, end, num_points):
    vect = end - start
    unit_vect = vect / np.linalg.norm(vect)
    distances = np.linspace(0, np.linalg.norm(vect), num_points)
    return np.array([start + distance * unit_vect for distance in distances])


def place_polymer_in_sphere(radius, num_atoms):
    telo1_pos = random_point_on_sphere(radius)
    telo2_pos = random_point_on_sphere(radius)
    while np.linalg.norm(telo1_pos - telo2_pos) < radius:
        telo2_pos = random_point_on_sphere(radius)

    polymer_positions = interpolate_points(telo1_pos, telo2_pos, num_atoms - 2)
    polymer_positions = np.vstack([telo1_pos, polymer_positions, telo2_pos])
    return polymer_positions


def plot_polymer(polymer_positions, sizes, r):
    fig = go.Figure()
    u, v = np.mgrid[0:2 * np.pi:100j, 0:np.pi:50j]
    x = r * np.cos(u) * np.sin(v)
    y = r * np.sin(u) * np.sin(v)
    z = r * np.cos(v)

    fig.add_trace(go.Mesh3d(
        x=x.flatten(),
        y=y.flatten(),
        z=z.flatten(),
        color='lightpink',
        opacity=0.1,
        alphahull=0
    ))

    start = 0
    colors = ['red', 'green', 'blue']
    c = -1
    for s, size in enumerate(sizes):
        positions = polymer_positions[start:start + size]
        start += size
        if s % 2 == 0:
            c += 1
        fig.add_trace(go.Scatter3d(
            x=positions[:, 0],
            y=positions[:, 1],
            z=positions[:, 2],
            mode='lines+markers',
            marker=dict(size=4, color=colors[c]),
            line=dict(color=colors[c], width=2)
        ))

    fig.update_layout(
        scene=dict(
            xaxis=dict(nticks=4, range=[-r - 1, r + 1]),
            yaxis=dict(nticks=4, range=[-r - 1, r + 1]),
            zaxis=dict(nticks=4, range=[-r - 1, r + 1]),
            aspectmode='cube'
        ),
        width=1920,
        height=1080,
        margin=dict(r=20, l=10, b=10, t=10)
    )

    fig.show()


if __name__ == "__main__":
    n_bonds = sum(poly_sizes) - n_poly
    n_angles = sum(poly_sizes) - 2 * n_poly
    ntype_atoms = max(poly_sizes)

    atoms_positions = []
    for size in poly_sizes:
        positions = place_polymer_in_sphere(radius - 0.5, size)
        atoms_positions.extend(positions)
    # plot_polymer(atoms_positions, poly_sizes, radius)

    atoms_positions = np.array(atoms_positions)
    atoms_id = list(range(1, sum(poly_sizes) + 1))

    atoms_molecules = []
    for ii_m, m in enumerate(poly_sizes):
        atoms_molecules.extend([ii_m + 1] * m)

    atoms_typeid = []
    for t in poly_sizes:
        atoms_typeid.extend(list(range(1, t + 1)))

    bonds_groups = np.zeros((sum(poly_sizes) - n_poly, 2), dtype=int)
    angles_groups = np.zeros((sum(poly_sizes) - 2 * n_poly, 3), dtype=int)
    start_indices = list(np.cumsum([1] + poly_sizes[:-1]))
    end_indices = list(np.cumsum(poly_sizes))
    b_counter = 0
    a_counter = 0
    for x, start in enumerate(start_indices):
        x_len = poly_sizes[x]
        for b in range(x_len - 1):
            bonds_groups[b_counter] = [start + b, start + b + 1]
            b_counter += 1
        for a in range(x_len - 2):
            angles_groups[a_counter] = [start + a, start + a + 1, start + a + 2]
            a_counter += 1

    init_file = './lammps/polymer.txt'
    with open(init_file, 'w') as f:
        f.write("\n")
        f.write("%8i     atoms\n" % sum(poly_sizes))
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

        atoms, bonds, angles = [], [], []
        for i, (pos, id_, type_, mol) in enumerate(zip(atoms_positions, atoms_id, atoms_typeid, atoms_molecules)):
            atoms.append("%8i %8i %8i %8.3f %8.3f %8.3f\n" % (id_, mol, type_, pos[0], pos[1], pos[2]))
        for i, bond in enumerate(bonds_groups):
            bonds.append("%8i %8i %8i %8i\n" % (i + 1, 1, bond[0], bond[1]))
        for i, angle in enumerate(angles_groups):
            angles.append("%8i %8i %8i %8i %8i\n" % (i + 1, 1, angle[0], angle[1], angle[2]))

        f.write("\nAtoms\n\n%s\n" % ("".join(atoms)))
        f.write("Bonds\n\n%s\n" % ("".join(bonds)))
        f.write("Angles\n\n%s\n" % ("".join(angles)))
        f.close()

    variable_file = './lammps/variables.txt'
    telo, cen, nottelo, middles = [[] for _ in range(4)]
    for s, e in zip(start_indices, end_indices):
        telo.append(s)
        telo.append(e)
        cen.append(s + (e - s) // 2)
        nottelo.append([s + 1, e - 1])
        middles.append([s + (e - s) // 4, s + 3 * (e - s) // 4])

    groups = ""
    groups += f"""group telo id {" ".join([f"{i}" for i in telo])}\n"""
    groups += f"""group cen id {" ".join([f"{i}" for i in cen])}\n"""
    groups += f"""group middle id {" ".join([f"{i[0]}:{i[1]}" for i in middles])}\n"""
    groups += f"""group nottelo id {" ".join([f"{i[0]}:{i[1]}" for i in nottelo])}\n"""

    p = 0
    for i in range(0, n_poly, 2):
        p += 1
        j1 = start_indices[i]
        j2 = end_indices[i + 1]
        groups += f"group Pair{p} id {j1}:{j2}\n"

    groups += "\n"
    for ii_p, poly in enumerate(poly_sizes):
        groups += f"group poly{ii_p + 1}end1 id {start_indices[ii_p]}\n"
        groups += f"group poly{ii_p + 1}end2 id {end_indices[ii_p]}\n"

    with open(variable_file, 'w') as f:
        f.write(variables)
        f.write("\n")
        f.write(groups)
        f.close()

    seeds = ""
    for i in range(1, 11):
        seeds += f"""variable seed{i} equal floor(random(1,10000,${'{seedone}'}))\n"""

    with open(variable_file, 'a') as f:
        f.write("\n")
        f.write(seeds)
        f.close()

    interact_file = './lammps/interact.txt'
    with open(interact_file, 'w') as f:
        f.write(interactions)
        f.close()
