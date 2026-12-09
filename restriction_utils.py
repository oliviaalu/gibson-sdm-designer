from Bio.Restriction import RestrictionBatch, CommOnly

def find_sites(seq, pattern):
    seq = seq.upper()
    pattern = pattern.upper()
    positions = []
    for i in range(len(seq) - len(pattern) + 1):
        if seq[i : i + len(pattern)] == pattern:
            positions.append(i)
    return positions

def site_change(original, mutant, pattern):
    before = len(find_sites(original, pattern))
    after = len(find_sites(mutant, pattern))
    if before > after:
        return "lost"
    elif after > before:
        return "gained"
    else:
        return "unchanged"

def reverse_comp(seq):
    seq = seq.upper()
    pairs = {"A": "T", "T": "A", "G": "C", "C": "G"}
    result = ""
    for letter in seq:
        result = result + pairs[letter]
    return(result[::-1])

def find_both(seq, pattern):
    top = find_sites(seq, pattern)
    bottom = find_sites(seq, reverse_comp(pattern))
    combined = top + bottom
    if reverse_comp(pattern) == pattern:
        return top
    else:
        return combined

def clean_enzymes(original, mutant, enzymes):
    valid = []
    for name, pattern in enzymes.items():
        before = len(find_both(original, pattern))
        after = len(find_both(mutant, pattern))
        if (before == 0 and after == 1) or (before == 1 and after == 0):
          valid.append(name)
    return valid

def fragment_sizes(seq_length, cuts):
    edges = [0] + sorted(cuts) + [seq_length]
    sizes = []
    for i in range(len(edges) - 1):
        size = edges[i+1] - edges[i]
        sizes.append(size)
    return sizes


def load_enzymes():
    enzymes = {}
    for e in RestrictionBatch(CommOnly):
        if len(e.site) < 6 or len(e.site) > 8:
            continue
        if not (set(e.site) <= set("ACGT")):
            continue
        enzymes[str(e)] = e.site
    return enzymes

def site_counts(seq, enzymes):
    return { name: len(find_both(seq, pattern)) for name, pattern in enzymes.items() }

def clean_from_counts(before, after):
    return sorted([name for name in before if (before[name], after[name]) in [(0, 1), (1, 0)]])