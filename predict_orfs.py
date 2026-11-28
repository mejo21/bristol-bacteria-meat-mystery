from Bio import SeqIO

sequences = list(SeqIO.parse("representative_sequences.fasta", "fasta"))

print("Number of sequences:", len(sequences))
for i in sequences:
    print(i.id, len(i.seq))

    print(set(i.seq))

for record in sequences:
    print(record.id)

    for strand, dna_seq in [(1, record.seq), (-1, record.seq.reverse_complement())]:
        for frame in range(3):
            length = 3 * ((len(dna_seq) - frame) // 3)
            protein = dna_seq[frame:frame + length].translate(table=11, to_stop=False)
            fragments = str(protein).split("*")
            longest_in_frame = max(fragments, key=len)

            print(strand, frame, len(longest_in_frame))

for record in sequences:
    dna = record.seq
    protein = dna.translate(table=11)

    print(record.id)
    print("First codon:", dna[:3])
    print("Last codon:", dna[-3:])
    print("Stop codons:", str(protein).count("*"))            

from Bio.SeqRecord import SeqRecord

aa_sequences = []

for record in sequences:
    dna = record.seq

    if str(dna[:3]).upper() == "GAC":
        aa_seq = dna.translate(table=11, to_stop=True)
    else:
        aa_seq = dna.translate(table=11, cds=True)

    aa_record = SeqRecord(
        aa_seq,
        id=record.id,
        description=""
    )

    aa_sequences.append(aa_record)
    print(record.id, len(aa_seq))

SeqIO.write(aa_sequences, "predicted_proteins.fasta", "fasta")    