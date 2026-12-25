"""All-atom systems: structure preparation, AMBER and CHARMM force fields, GROMACS/AMBER/OpenMM input.

``spec`` reads the YAML file, ``chemistry`` decides mutations, protonation and disulfides,
``prepare`` cleans and repairs the structure, ``amber`` and ``charmm`` build the topology with the
tools of their force field, ``engines`` writes the run files and ``build`` ties the stages together.
``scripts`` holds stand-alone programs that are copied into the build and run with the Python that
has ParmEd/OpenMM/RDKit, so that every step can be repeated by hand.
"""
