import yaml
import numpy as np


def random_point_inside_sphere(radius):
    u = np.random.random()
    theta = np.random.uniform(0, 2 * np.pi)
    phi = np.random.uniform(0, np.pi)
    r = radius * u
    x = r * np.sin(phi) * np.cos(theta)
    y = r * np.sin(phi) * np.sin(theta)
    z = r * np.cos(phi)
    return np.array([x, y, z])


def random_point_on_cap_sphere(radius, phi_max=np.pi / 6):
    theta = np.random.uniform(0, 2 * np.pi)
    u = np.random.uniform(np.cos(phi_max), 1)
    phi = np.arccos(u)
    x = radius * np.sin(phi) * np.cos(theta)
    y = radius * np.sin(phi) * np.sin(theta)
    z = radius * np.cos(phi)
    return np.array([x, y, z])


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


def place_polymer_bouquet(radius, num_atoms):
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


def place_polymer_stick(radius, num_atoms):
    telo1_pos = random_point_on_sphere(radius)
    telo2_pos = random_point_on_sphere(radius)
    while np.linalg.norm(telo1_pos - telo2_pos) < radius:
        telo2_pos = random_point_on_sphere(radius)

    polymer_positions = interpolate_points(telo1_pos, telo2_pos, num_atoms)
    return polymer_positions


def read_yaml(path: str) -> dict:

    with open(path, 'r') as file:
        data = yaml.safe_load(file)

    return data