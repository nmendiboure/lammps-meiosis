import os
import random
import numpy as np
from os.path import join, dirname

import writer.variables as wvar
import writer.config as wcon
import writer.calib as wcal
import writer.interacts as wint
import writer.simu as wsim

import utils as ut
import log

logger = log.logger

__CWD__ = os.getcwd()


def make_polymer(yaml_path: str, lmp_dir: str = ""):
    if lmp_dir == "":
        lmp_dir = join(dirname(__CWD__), 'lammps')
    if not os.path.exists(lmp_dir):
        os.makedirs(lmp_dir)

    params = ut.read_yaml(yaml_path)

    np.random.seed(params['seed'])
    random.seed(params['seed'])
    
    n_atoms = sum(params['poly_sizes'])
    n_bonds = sum(params['poly_sizes']) - params['n_poly']
    n_angles = sum(params['poly_sizes']) - 2 * params['n_poly']
    ntype_atoms = max(params['poly_sizes'])
    ntype_bonds = 2
    ntype_angles = 1

    logger.info(f"Creating polymer with {params['n_poly']} chromosomes")
    logger.info(f"Chromosome sizes: {params['poly_sizes']}")
    logger.info(f"radius: {params['radius']}")
    logger.info(f"Number of atoms: {n_atoms}")
    logger.info(f"Number of bonds: {n_bonds}")
    logger.info(f"Number of angles: {n_angles}")
    logger.info(f"Number of atom types: {ntype_atoms}")
    logger.info(f"Number of bond types: {ntype_bonds}")
    logger.info(f"Number of angle types: {ntype_angles}")
    logger.info(f"Loop size: {params['loop_size']}")
    logger.info(f"Dump every: {params['dump_every']}")
    logger.info(f"Number of loops: {params['n_loops']}")
    logger.info(f"RTM probability: {params['rtm_proba']}")
    logger.info(f"RTM magnitude: {params['rtm_mag']}")
    logger.info(f"kon1: {params['kon1']}")
    logger.info(f"kon2: {params['kon2']}")
    logger.info(f"koff: {params['koff']}")

    atoms_positions = []
    for size in params['poly_sizes']:
        if params['mode'] == "bouquet":
            positions = ut.place_polymer_bouquet(params['radius'] - 0.2, size)
        else:
            positions = ut.place_polymer_stick(params['radius'] - 0.2, size)
        atoms_positions.extend(positions)
    atoms_positions = np.array(atoms_positions)
    # plot_polymer(atoms_positions, params['poly_sizes'], params['radius'])

    atoms_positions = np.array(atoms_positions)
    atoms_id = list(range(1, sum(params['poly_sizes']) + 1))

    atoms_molecules = []
    for ii_m, m in enumerate(params['poly_sizes']):
        atoms_molecules.extend([ii_m + 1] * m)

    atoms_typeid = []
    for t in params['poly_sizes']:
        atoms_typeid.extend(list(range(1, t + 1)))

    bonds_groups = np.zeros((sum(params['poly_sizes']) - params['n_poly'], 2), dtype=int)
    angles_groups = np.zeros((sum(params['poly_sizes']) - 2 * params['n_poly'], 3), dtype=int)
    start_indices = list(np.cumsum([1] + params['poly_sizes'][:-1]))
    end_indices = list(np.cumsum(params['poly_sizes']))
    b_counter = 0
    a_counter = 0
    for x, start in enumerate(start_indices):
        x_len = params['poly_sizes'][x]
        for b in range(x_len - 1):
            bonds_groups[b_counter] = [start + b, start + b + 1]
            b_counter += 1
        for a in range(x_len - 2):
            angles_groups[a_counter] = [start + a, start + a + 1, start + a + 2]
            a_counter += 1

    # Adding SPB like particle that will be bonded to the telomeres with 'fictive spring'
    spb_pos = [0, 0, params['radius']]
    spb_id = sum(params['poly_sizes']) + 1
    atoms_positions = np.vstack((atoms_positions, spb_pos))
    n_atoms += 1
    ntype_atoms += 1
    ntype_bonds += 1
    additional_pole_bonds = 2 * params['n_poly']
    n_bonds += additional_pole_bonds
    atoms_id.append(spb_id)
    atoms_molecules.append(params['n_poly'] + 1)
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
    for i in range(0, params['n_poly'], 2):
        p += 1
        j1 = start_indices[i]
        j2 = end_indices[i + 1]
        groups += f"group Pair{p} id {j1}:{j2}\n"

    groups += "\n"
    for ii_p, poly in enumerate(params['poly_sizes']):
        groups += f"group poly{ii_p + 1}end1 id {start_indices[ii_p]}\n"
        groups += f"group poly{ii_p + 1}end2 id {end_indices[ii_p]}\n"

    variable_file = 'variables.txt'
    interact_file = 'interact.txt'
    config_file = 'config.txt'
    calib_file = 'calib.in'

    """
    #########
    # Write #
    #########
    """

    wvar.write(
        path=join(lmp_dir, variable_file),
        n_atoms=n_atoms,
        n_poly=params['n_poly'],
        r_nuc=params['radius'],
        n_seed=10,
        loop_size=params['loop_size'],
        dump_every=params['dump_every'],
        n_loops=params['n_loops'],
        grav=0.0,
        rtm_mag=params['rtm_mag'],
        rtm_proba=params['rtm_proba'],
        r_min1=params['rmin1'],
        r_min2=params['rmin2'],
        kon1=params['kon1'],
        kon2=params['kon2'],
        koff=params['koff'],
        groups=groups
    )

    wint.write(
        path=join(lmp_dir, interact_file),
        mode=params['mode']
    )

    wcon.write(
        join(lmp_dir, config_file),
        params['box_factor'],
        params['radius'],
        params['mass'],
        n_atoms,
        n_bonds,
        n_angles,
        ntype_atoms,
        ntype_bonds,
        ntype_angles,
        atoms,
        bonds,
        angles
    )

    wcal.write(
        path=join(lmp_dir, calib_file),
        mode=params['mode'],
        seed0=params['seed'],
        simname="meiosis",
        config=config_file,
        variables=variable_file,
        interactions=interact_file
    )

    wsim.write(
        lmp_dir=lmp_dir,
        seed0=params['seed'],
        simname="meiosis",
        variables=variable_file,
        n_poly=params['n_poly'],
        poly_sizes=params['poly_sizes']
    )

    logger.info(f"Polymer created in {lmp_dir}")


if __name__ == "__main__":
    make_polymer("params.yaml")
