Only scripts/map_identity_topdb-v4.ipynb needs to be ran. It :
1 - runs compute_conservation.py
2 - Maps the alignment results to a PDB structure.
3 - Writes out and runs color_conservation-*.pml to generate PNGs.

Input/ contains the base PDB structure and the MSA from Clustalo. Sequences were fetched manually from Uniprot.