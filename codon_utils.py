from Bio.Data import CodonTable

table = CodonTable.standard_dna_table

def codons_for(aa):
   found = []
   for codon, amino in table.forward_table.items():
    if amino == aa:
        found.append(codon)
   return found

def num_diffs(a,b):
    count = 0
    for i in range(3):
        if a[i] != b[i]:
            count = count+1
    return count

def codons_rank(og_codon, new_aa):
    options = codons_for(new_aa)
    options = [x for x in options if x != og_codon]
    return sorted(options, key=lambda c:
        num_diffs(og_codon, c))

def codon_swap(dna_seq, orf_start, aa_pos, new_codon):
    codon_start = orf_start + (aa_pos-1)*3
    dna_new = dna_seq[:codon_start] + new_codon + dna_seq[codon_start + 3:]
    return dna_new

def mutate_codon(dna_seq, orf_start, aa_pos, new_aa):
    codon_start = orf_start + (aa_pos-1)*3
    current_codon = dna_seq[codon_start : codon_start + 3]
    if current_codon in codons_for(new_aa):
        raise ValueError(f"position {aa_pos} is already {new_aa}, nothing to change")
    options = codons_rank(current_codon, new_aa)
    if len(options) == 0:
        raise ValueError(f"couldnt find codon for {new_aa} at position {aa_pos}")
    best = options[0]
    dna_new = codon_swap(dna_seq, orf_start, aa_pos, best)
    return dna_new, best
