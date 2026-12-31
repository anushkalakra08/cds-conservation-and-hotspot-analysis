import matplotlib.pyplot as plt
from Bio import SeqIO


def translate_longest_orf(seq):
    """Scans all ATG start codons in mRNA and returns the longest translated protein (skips 5' uORFs)."""
    best_protein = ""
    start = 0

    while True:
        atg_index = seq.find("ATG", start)
        if atg_index == -1:
            break
        # Slice from the start codon to the end
        sub_seq = seq[atg_index:]

        # Trim trailing 1 or 2 bases so the length is a multiple of 3
        trim_length = len(sub_seq) - (len(sub_seq) % 3)
        trimmed_seq = sub_seq[:trim_length]

        protein = trimmed_seq.translate(to_stop=True)
        if len(protein) > len(best_protein):
            best_protein = protein

        start = atg_index + 1


    if not best_protein:
        raise ValueError("No valid ATG start codon found in sequence.")

    return best_protein


# 1. Read CD59 mRNA sequences
records = list(SeqIO.parse("strains.fasta", "fasta"))

if len(records) < 2:
    print("Error: Make sure strains.fasta has at least 2 sequences!")
    exit()

strain1 = records[0]
strain2 = records[1]

# 2. Translate the true coding sequence (128 aa)
protein1 = translate_longest_orf(strain1.seq)
protein2 = translate_longest_orf(strain2.seq)

print(f"Isoform 1 ({strain1.id}) | mRNA Length: {len(strain1.seq)} bp | Protein")
print(f" Length: {len(protein1)} aa")
print(f"Isoform 2 ({strain2.id}) | mRNA Length: {len(strain2.seq)} bp | Protein")
print(f" Length: {len(protein2)} aa")
print("-" * 60)

# 3. Compare amino acids
min_length = min(len(protein1), len(protein2))
mutations = []
mutation_positions = []

for i in range(min_length):
    if protein1[i] != protein2[i]:
        mutations.append(f"Position {i + 1}: {protein1[i]} -> {protein2[i]}")
        mutation_positions.append(i + 1)

print(f"Total Amino Acid Mutations Found: {len(mutations)}")
for m in mutations:
    print(" •", m)

# 4. Group mutations into 100-amino-acid bins
bin_size = 100
region_labels = []
mutation_counts = []

for start in range(1, min_length + 1, bin_size):
    end = min(start + bin_size - 1, min_length)
    region_labels.append(f"{start}-{end}")
    count = sum(1 for pos in mutation_positions if start <= pos <= end)
    mutation_counts.append(count)

# 5. Plot and save chart
plt.figure(figsize=(10, 5))
plt.bar(region_labels, mutation_counts, color="#2b7bba", edgecolor="black")

plt.title(f"CD59 Protein Conservation: {strain1.id} vs {strain2.id}", fontsize=12)
plt.xlabel("Protein Region (Amino Acid Position)", fontsize=10)
plt.ylabel("Number of Mutations", fontsize=10)
plt.ylim(0, max(mutation_counts) + 1 if max(mutation_counts) > 0 else 5)
plt.xticks(rotation=45, ha="right")
plt.tight_layout()

plt.savefig("cd59_conservation.png", dpi=300)
print("\nSaved chart as cd59_conservation.png!")
plt.show()
