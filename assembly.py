from Bio.Seq import Seq
from restriction_utils import find_both

def assemble(seq, a_start, d_end, ov_start, ov_end):
    ov_len = ov_end - ov_start
    frag_ab = seq[a_start:ov_end]
    frag_cd = seq[ov_start:d_end]
    if frag_ab[-ov_len:] != frag_cd[:ov_len]:
        raise ValueError("overlap mismatch")
    return frag_ab + frag_cd[ov_len:]

def translate_orf(seq, orf_start):
    seq = seq.upper()
    orf = seq[orf_start:]
    orf = orf[: (len(orf) // 3) * 3]
    protein = str(Seq(orf).translate())
    stop = protein.find("*")
    if stop != -1:
        protein = protein[:stop]
    return protein

def verify_mutation(orig_protein, new_protein, aa_pos, expected_aa):
    problems = []
    if len(orig_protein) != len(new_protein):
        problems.append("protein length changed")
    if aa_pos - 1 < len(new_protein):
        observed = new_protein[aa_pos-1]
    else:
        observed = "(missing)"
    if observed != expected_aa:
        problems.append(f"position {aa_pos}: expected {expected_aa}, got {observed}")
    for i in range(min(len(orig_protein), len(new_protein))):
        if i == aa_pos-1:
            continue
        if orig_protein[i] != new_protein[i]:
            problems.append(f"unexpected change at {i + 1}: {orig_protein[i]} -> {new_protein[i]}")
    return (len(problems) == 0, problems)

def verify_mutations(orig_protein, new_protein, expected):
    problems = []
    if len(orig_protein) != len(new_protein):
        problems.append("protein length changed")
    for pos, aa in expected.items():
        i = pos - 1
        if i < len(new_protein):
            observed = new_protein[i]
        else:
            observed = "(missing)"
        if observed != aa:
            problems.append(f"position {pos}: expected {aa}, got {observed}")
    for i in range(min(len(orig_protein), len(new_protein))):
        if i+1 in expected:
            continue
        if orig_protein[i] != new_protein[i]:
            problems.append(f"unexpected change at {i + 1}: {orig_protein[i]} -> {new_protein[i]}")
    return (len(problems) == 0, problems)

def verify_site(original, assembled, pattern, expect_gain):
    before = len(find_both(original, pattern))
    after  = len(find_both(assembled, pattern))
    if expect_gain:
        passed = (before == 0 and after == 1)
    else:
        passed = (before == 1 and after == 0)
    return (passed, before, after)
