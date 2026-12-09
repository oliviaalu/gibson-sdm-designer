from restriction_utils import find_both
from tm_utils import wallace
from restriction_utils import find_both, reverse_comp
from restriction_utils import find_both, reverse_comp, load_enzymes

def unique_sites_in_window(seq, enzymes, window_start, window_end):
    result = {}
    for name, pattern in enzymes.items():
        positions = find_both(seq, pattern)
        if len(positions) != 1:
            continue
        pos = positions[0]
        if (pos < window_start) or (pos >= window_end):
            continue
        result[name] = pos
    return result

def design_flanking(seq, cut_pos, direction, tm_lo=48, tm_hi=54, min_len=16, ext_max=56):
    seq = seq.upper()
    extended = None 
    for length in range(min_len, len(seq) + 1):
        if direction == 1:
            start = cut_pos
            end = cut_pos + length
        else:
            start = cut_pos + 1 - length
            end = cut_pos + 1
        if start < 0 or end > len(seq):
            break
        window = seq[start : end]
        tm = wallace(window)
        primer = window if direction == 1 else reverse_comp(window)
        if tm_lo <= tm <= tm_hi:
            return primer, start, end, tm, False 
        if extended is None and tm_hi < tm <= ext_max and primer[-1] in "AT":
            extended = (primer, start, end, tm, True)
        if tm > ext_max:
            break
    if extended is not None:
        return extended
    raise ValueError("couldn't find a primer with Tm in range")

def rank_candidates(candidates, target_tm=51, preferred=[]):
    def score(c):
        tm_gap = abs(c["tm"] - target_tm)
        rank = preferred.index(c["enzyme"]) if c["enzyme"] in preferred else len(preferred)
        return (c["extended"], tm_gap, rank, c["enzyme"], c["start"])
    return sorted(candidates, key=score)

def design_ad(seq, b_start, c_end, enzymes, preferred, near=700, far=1000, tm_lo=48, tm_hi=54):
    a_win_end   = max(0, b_start - near)
    a_win_start = max(0, b_start - far)
    d_win_start = min(len(seq), c_end + near)
    d_win_end   = min(len(seq), c_end + far)
    a_sites = unique_sites_in_window(seq, enzymes, a_win_start, a_win_end)
    d_sites = unique_sites_in_window(seq, enzymes, d_win_start, d_win_end)
    a_cands = build_candidates(seq, a_sites, enzymes, 1, preferred, tm_lo, tm_hi)
    d_cands = build_candidates(seq, d_sites, enzymes, -1, preferred, tm_lo, tm_hi)
    return a_cands, d_cands

def build_candidates(seq, sites, enzymes, direction, preferred, tm_lo=48, tm_hi=54):
    candidates = []
    for name, pos in sites.items():
        if direction == 1:
            cut = pos
        else:
            cut = pos + len(enzymes[name]) - 1
        try:
            primer, start, end, tm, extended = design_flanking(seq, cut, direction, tm_lo, tm_hi)
        except ValueError:
            continue
        candidates.append({"enzyme": name, "tm": tm, "primer": primer, "start": start, "end": end, "extended": extended})
    return rank_candidates(candidates, 51, preferred)