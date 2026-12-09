from tm_utils import wallace
from tm_utils import wallace
from restriction_utils import reverse_comp

def walk_left(seq, anchor, min_tm):
    seq = seq.upper()
    start = anchor
    while start >= 0:
        window = seq[start : anchor + 1]
        if wallace(window) >= min_tm and seq[start] in "GC":
            return start
        start = start - 1
    raise ValueError("couldn't reach the target Tm")

def walk_right(seq, anchor, min_tm):
    seq = seq.upper()
    end = anchor + 1
    while end <= len(seq):
        window = seq[anchor : end]
        if wallace(window) >= min_tm and window[-1] in "GC":
            return end
        end = end + 1
    raise ValueError("couldn't reach the target Tm")

def design_bc(seq, original, first_mut, last_mut, tm_lo=48, tm_hi=54):
    diffs = mismatches(original, seq)
    if len(diffs) == 0:
        raise ValueError("the 2 sequences are identical")
    b_start = walk_left(seq, first_mut - 1, tm_lo)
    ov_end = last_mut + 1
    while seq[ov_end - 1] not in "GC":
        ov_end += 1
    c_end = walk_right(seq, last_mut + 1, tm_lo)
    ov_start = best_overlap_start(seq, b_start, ov_end, c_end, first_mut, tm_lo, tm_hi)
    primer_b = reverse_comp(seq[b_start : ov_end])
    primer_c = seq[ov_start : c_end]
    b_anneal_end = min(diffs)
    c_anneal_start = max(diffs) + 1
    tm_b = wallace(seq[b_start : b_anneal_end])
    tm_c = wallace(seq[c_anneal_start : c_end])
    if ov_start < b_start:
        raise ValueError(f"overlap starts at {ov_start}, before primer B starts at {b_start}")
    if ov_end >= c_end:
          raise ValueError(f"overlap ends at {ov_end}, leaving no room for primer C (ends at {c_end})")
    return {"primer_b": primer_b, "primer_c": primer_c, "tm_b": tm_b, "tm_c": tm_c, "b_start": b_start, "ov_start": ov_start, "ov_end": ov_end, "c_end": c_end}

def mismatches(original, mutated):
    if len(original) != len(mutated):
        raise ValueError(f"2 lengths dont match")  
    found = []
    for i in range(len(original)):
         if original[i] != mutated[i]:
            found.append(i)
    return found

def best_overlap_start(seq, b_start, ov_end, c_end, first_mut, tm_lo=48, tm_hi=54):
    len_b = ov_end - b_start
    best = None
    best_gap = None
    for start in range(b_start, first_mut + 1):
        if seq[start] not in "GC":
            continue
        tm = wallace(seq[start : ov_end])
        if tm < tm_lo or tm > tm_hi:
           continue
        len_c = c_end - start
        gap = abs(len_b - len_c)
        if best_gap is None or gap < best_gap:
            best = start
            best_gap = gap
    if best is None:
        raise ValueError("no overlap start gives a Tm in range")
    return best

