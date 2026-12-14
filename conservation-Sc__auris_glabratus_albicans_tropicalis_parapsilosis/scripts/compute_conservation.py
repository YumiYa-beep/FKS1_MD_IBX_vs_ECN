"""
Compute combined + pairwise conservation scores for FKS1 (S. cerevisiae)
vs C. glabrata, C. auris (Candidozyma auris), C. albicans, from a
Clustal Omega alignment, and write them out per YEAST residue number
(gaps in the yeast sequence are skipped).

Outputs:
  - conservation_scores.csv   (one row per yeast residue)
  - yeast_ungapped.fasta      (yeast sequence with gaps removed, for sanity checks)
"""

from Bio import SeqIO
from Bio.Align import substitution_matrices

ALIGNMENT_FASTA = "../input/clustalo-I20260819-054737-0159-98341439-p1m/clustalo-I20260819-054737-0159-98341439-p1m.fa"
OUT_CSV = "../tables/conservation_scores.csv"

blosum62 = substitution_matrices.load("BLOSUM62")

records = list(SeqIO.parse(ALIGNMENT_FASTA, "fasta"))
assert len(records) == 6, f"Expected 6 sequences, found {len(records)}"

# First sequence = reference (S. cerevisiae)
ref = records[0]
others = records[1:]

# Give short names
def short_name(rec):
    if "CANGB" in rec.id:
        return "C_glabrata"
    if "CANAR" in rec.id:
        return "C_auris"
    if "CANAL" in rec.id:
        return "C_albicans"
    if "CANPC" in rec.id:
        return "C_parapsilosis"
    if "CANTR" in rec.id:
        return "C_tropicalis"    
    return rec.id.split("|")[-1]

other_names = [short_name(r) for r in others]
print("Reference:", ref.id)
print("Others:", other_names)

aln_len = len(ref.seq)
for r in records:
    assert len(r.seq) == aln_len, "Sequences are not the same alignment length!"

def blosum_score(a, b):
    """Return raw BLOSUM62 score for a pair of residues (handles gaps)."""
    if a == "-" or b == "-":
        return None
    try:
        return blosum62[a, b]
    except KeyError:
        return blosum62[b, a]

rows = []
yeast_resnum = 0  # 1-based residue number in the ungapped yeast sequence

for col in range(aln_len):
    ref_aa = ref.seq[col]
    if ref_aa == "-":
        continue  # this alignment column has no yeast residue -> skip (no PDB position)
    yeast_resnum += 1

    other_aas = [str(o.seq[col]) for o in others]

    # ---- Identity-based combined score ----
    # fraction of the OTHER 3 species with an amino acid IDENTICAL to yeast
    # (gaps in the other species count as "not identical")
    n_identical = sum(1 for aa in other_aas if aa == ref_aa and aa != "-")
    combined_identity = n_identical / len(others)

    # ---- Pairwise identity (1 = identical, 0 = not) ----
    pairwise_identity = {}
    for name, aa in zip(other_names, other_aas):
        pairwise_identity[name] = 1 if (aa == ref_aa and aa != "-") else 0

    # ---- Pairwise similarity (BLOSUM62 score, gap = NA) ----
    pairwise_similarity = {}
    for name, aa in zip(other_names, other_aas):
        pairwise_similarity[name] = blosum_score(ref_aa, aa)

    row = {
        "yeast_resnum": yeast_resnum,
        "yeast_aa": ref_aa,
        "combined_identity_frac": round(combined_identity, 3),
    }
    for name, aa in zip(other_names, other_aas):
        row[f"{name}_aa"] = aa
    for name in other_names:
        row[f"{name}_identical"] = pairwise_identity[name]
    for name in other_names:
        row[f"{name}_blosum62"] = pairwise_similarity[name]

    rows.append(row)

# ---- Write CSV ----
import csv
fieldnames = list(rows[0].keys())
with open(OUT_CSV, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)

print(f"\nWrote {len(rows)} residues to {OUT_CSV} \n")
# print("Columns:", fieldnames)

# quick sanity summary
frac_fully_conserved = sum(1 for r in rows if r["combined_identity_frac"] == 1.0) / len(rows)
print(f"Fraction of Fks1 residues identical in all 6 species: {frac_fully_conserved:.2%}")

frac_fully_conserved_alb = sum(1 for r in rows if r["C_albicans_identical"] == 1.0) / len(rows)
print(f"Fraction of Fks1 residues identical between cerevisiae and albicans : {frac_fully_conserved_alb:.2%}")

frac_fully_conserved_auris = sum(1 for r in rows if r["C_auris_identical"] == 1.0) / len(rows)
print(f"Fraction of Fks1 residues identical between cerevisiae and auris : {frac_fully_conserved_auris:.2%}")

frac_fully_conserved_parp = sum(1 for r in rows if r["C_parapsilosis_identical"] == 1.0) / len(rows)
print(f"Fraction of Fks1 residues identical between cerevisiae and parapsilosis : {frac_fully_conserved_parp:.2%}")

frac_fully_conserved_trop = sum(1 for r in rows if r["C_tropicalis_identical"] == 1.0) / len(rows)
print(f"Fraction of Fks1 residues identical between cerevisiae and tropicalis : {frac_fully_conserved_trop:.2%}")

frac_fully_conserved_glab = sum(1 for r in rows if r["C_glabrata_identical"] == 1.0) / len(rows)
print(f"Fraction of Fks1 residues identical between cerevisiae and glabratus : {frac_fully_conserved_glab:.2%}")

