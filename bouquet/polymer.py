import os
import random
import numpy as np
import plotly.graph_objects as go
from os.path import join

import writer


cwd = os.getcwd()
lmp_dir = join(cwd, 'lammps')
if not os.path.exists(lmp_dir):
    os.makedirs(lmp_dir)


def random_point_on_cap_sphere(radius, phi_max=np.pi / 6):
    theta = np.random.uniform(0, 2 * np.pi)
    u = np.random.uniform(np.cos(phi_max), 1)
    phi = np.arccos(u)
    x = radius * np.sin(phi) * np.cos(theta)
    y = radius * np.sin(phi) * np.sin(theta)
    z = radius * np.cos(phi)
    return np.array([x, y, z])


def random_point_inside_sphere(radius):
    u = np.random.random()
    theta = np.random.uniform(0, 2 * np.pi)
    phi = np.random.uniform(0, np.pi)
    r = radius * u
    x = r * np.sin(phi) * np.cos(theta)
    y = r * np.sin(phi) * np.sin(theta)
    z = r * np.cos(phi)
    return np.array([x, y, z])

def interpolate_points(start, end, num_points):
    vect = end - start
    unit_vect = vect / np.linalg.norm(vect)
    distances = np.linspace(0, np.linalg.norm(vect), num_points)
    return np.array([start + distance * unit_vect for distance in distances])


def place_folded_polymer_in_sphere(radius, num_atoms):
    centromere = random_point_inside_sphere(radius)
    telo1_pos = random_point_on_cap_sphere(radius)
    telo2_pos = random_point_on_cap_sphere(radius)

    if num_atoms % 2 == 0:
        first_half = interpolate_points(telo1_pos, centromere, (num_atoms // 2 + 1))
        second_half = interpolate_points(centromere, telo2_pos, (num_atoms // 2))
        polymer_positions = np.concatenate((first_half[:-1], second_half[:]))
    else:
        first_half = interpolate_points(telo1_pos, centromere, (num_atoms // 2 + 1))
        second_half = interpolate_points(centromere, telo2_pos, (num_atoms // 2 + 1))
        polymer_positions = np.concatenate((first_half[:-1], second_half))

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
    pi = np.pi
    seed = 1999
    np.random.seed(seed)
    random.seed(seed)

    radius = 12.0
    box_factor = 1.1
    n_poly = 4
    poly_sizes = [40, 40, 50, 50]
    n_atoms = sum(poly_sizes)
    n_bonds = sum(poly_sizes) - n_poly
    n_angles = sum(poly_sizes) - 2 * n_poly
    ntype_atoms = max(poly_sizes)
    ntype_bonds = 2
    ntype_angles = 1

    kon1 = 0.85
    kon2 = 0.01
    rmin1 = 1
    rmin2 = 1
    koff = 0.0000125
    rtm_proba = 0.25
    rtm_mag = 7.5
    n_loops = 2000
    loop_size = 2000
    dump_every = 200
    simname = "meiosis"

    atoms_positions = []
    for size in poly_sizes:
        positions = place_folded_polymer_in_sphere(radius - 0.2, size)
        atoms_positions.extend(positions)
    atoms_positions = np.array(atoms_positions)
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

    # Adding SPB like particle that will be bonded to the telomeres with 'fictive spring'
    spb_pos = [0, 0, radius]
    spb_id = sum(poly_sizes) + 1
    atoms_positions = np.vstack((atoms_positions, spb_pos))
    n_atoms += 1
    ntype_atoms += 1
    ntype_bonds += 1
    additional_pole_bonds = 2 * n_poly
    n_bonds += additional_pole_bonds
    atoms_id.append(spb_id)
    atoms_molecules.append(n_poly + 1)
    atoms_typeid.append(ntype_atoms)

    for s, e in zip(start_indices, end_indices):
        bonds_groups = np.vstack((bonds_groups, [s, spb_id]))
        bonds_groups = np.vstack((bonds_groups, [e, spb_id]))

    init_file = './lammps/polymer.txt'
    atoms, bonds, angles = [], [], []
    for i, (pos, id_, type_, mol) in enumerate(zip(atoms_positions, atoms_id, atoms_typeid, atoms_molecules)):
        atoms.append("%8i %8i %8i %8.3f %8.3f %8.3f\n" % (id_, mol, type_, pos[0], pos[1], pos[2]))
    for i, bond in enumerate(bonds_groups):
        if i < (n_bonds - additional_pole_bonds):
            bonds.append("%8i %8i %8i %8i\n" % (i + 1, 1, bond[0], bond[1]))
        else:
            bonds.append("%8i %8i %8i %8i\n" % (i + 1, 3, bond[0], bond[1]))
    for i, angle in enumerate(angles_groups):
        angles.append("%8i %8i %8i %8i %8i\n" % (i + 1, 1, angle[0], angle[1], angle[2]))

    telo, cen, nottelo, middles = [[] for _ in range(4)]
    for s, e in zip(start_indices, end_indices):
        telo.append(s)
        telo.append(e)
        cen.append(s + (e - s) // 2)
        nottelo.append([s + 1, e - 1])
        middles.append([s + (e - s) // 4, s + 3 * (e - s) // 4])

    groups = ""
    groups += f"""group pole id {spb_id}\n"""
    groups += f"""group telo id {" ".join([f"{i}" for i in telo])}\n"""
    groups += f"""group cen id {" ".join([f"{i}" for i in cen])}\n"""
    groups += f"""group middle id {" ".join([f"{i[0]}:{i[1]}" for i in middles])}\n"""
    groups += f"""group nottelo id {" ".join([f"{i[0]}:{i[1]}" for i in nottelo])}\n"""
    groups += f"""group allbutpole id {f"{atoms_id[0]}:{atoms_id[-2]}"}\n"""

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

    variable_file = 'variables.txt'
    interact_file = 'interact.txt'
    config_file = 'config.txt'
    calib_file = 'calib.in'

    writer.write_variables(
        path=join(lmp_dir, variable_file),
        n_atoms=n_atoms,
        n_poly=n_poly,
        r_nuc=radius,
        n_seed=10,
        loop_size=loop_size,
        dump_every=dump_every,
        n_loops=n_loops,
        grav=0.0,
        rtm_mag=rtm_mag,
        rtm_proba=rtm_proba,
        r_min1=rmin1,
        r_min2=rmin2,
        kon1=kon1,
        kon2=kon2,
        koff=koff,
        groups=groups
    )

    writer.write_interactions(join(lmp_dir, interact_file))
    writer.write_config(join(lmp_dir, config_file), box_factor, radius, poly_sizes, n_atoms, n_bonds,
                        n_angles, ntype_atoms, ntype_bonds, ntype_angles, atoms, bonds, angles)
    writer.write_calib(join(lmp_dir, calib_file), seed, "meiosis", config_file, variable_file, interact_file)
    writer.write_lammps(lmp_dir, seed, "meiosis", variable_file, n_poly, poly_sizes)
