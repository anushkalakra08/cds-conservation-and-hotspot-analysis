import matplotlib.pyplot as plt
from Bio import SeqIO


records = list(SeqIO.parse("viral_strains.fasta", "fasta"))

if len(records) < 2:
    print("Error: Make sure viral_strains.fasta has at least 2 sequences!")
    exit()

strain1 = records[0]
strain2 = records[1]


protein1 = strain1.seq.translate(to_stop=True)
protein2 = strain2.seq.translate(to_stop=True)

print(f"Strain 1 ({strain1.id}) | CDS Length: {len(strain1.seq)} bp | Protein")
print(f" Length: {len(protein1)} aa")
print(f"Strain 2 ({strain2.id}) | CDS Length: {len(strain2.seq)} bp | Protein")
print(f" Length: {len(protein2)} aa")
print("-" * 60)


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


bin_size = 100
region_labels = []
mutation_counts = []

for start in range(1, min_length + 1, bin_size):
    end = min(start + bin_size - 1, min_length)
    region_labels.append(f"{start}-{end}")
    count = sum(1 for pos in mutation_positions if start <= pos <= end)
    mutation_counts.append(count)


plt.figure(figsize=(10, 5))
plt.bar(region_labels, mutation_counts, color="#2b7bba", edgecolor="black")

plt.title(f"Viral Mutation Hotspots: {strain1.id} vs {strain2.id}", fontsize=12)
plt.xlabel("Protein Region (Amino Acid Position)", fontsize=10)
plt.ylabel("Number of Mutations", fontsize=10)
plt.ylim(0, max(mutation_counts) + 1 if max(mutation_counts) > 0 else 5)
plt.xticks(rotation=45, ha="right")
plt.tight_layout()

plt.savefig("viral_mutation_hotspots.png", dpi=300)
print("\nSaved chart as viral_mutation_hotspots.png!")
plt.show()
