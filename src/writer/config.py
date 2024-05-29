
def write(
        path,
        box_factor,
        radius,
        mass,
        n_atoms,
        n_bonds,
        n_angles,
        ntype_atoms,
        ntype_bonds,
        ntype_angles,
        atoms,
        bonds,
        angles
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
        masses = {"%i" % i: mass for i in range(1, ntype_atoms + 1)}
        f.write("\n".join(["         %i          %.2f" % (i, masses["%i" % i]) for i in range(1, ntype_atoms + 1)]))

        f.write("\nAtoms\n\n%s\n" % ("".join(atoms)))
        f.write("Bonds\n\n%s\n" % ("".join(bonds)))
        f.write("Angles\n\n%s\n" % ("".join(angles)))
        f.close()
