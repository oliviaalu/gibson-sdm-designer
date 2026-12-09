from Bio.Seq import Seq
from codon_utils import mutate_codon, codons_for, codon_swap, num_diffs
from primer_bc import design_bc, mismatches
from primer_ad import design_ad
from restriction_utils import load_enzymes, clean_enzymes, find_both, site_counts, clean_from_counts
from assembly import assemble, translate_orf, verify_mutation, verify_mutations, verify_site
from neb_catalog import PREFERRED, NEB_CATALOG

def parse_label(label):
    label = label.strip().upper()
    old = label[0]
    new = label[-1]
    number = label[1:-1]
    return old, int(number), new

def parse_labels(text):
    labels = text.split(",")
    parsed = [parse_label(x) for x in labels]
    seen = set()
    for old, number, new in parsed:
        if number in seen:
            raise ValueError(f"position {number} appears more than once in the label")
        seen.add(number)
    return parsed

def find_orf_candidates(seq, mutations):
    seq = seq.upper()
    found = []
    pos = 0
    while True:
        atg = seq.find("ATG", pos)
        if atg == -1:
            break
        ok = True
        for old, aa_pos, new in mutations:
            start = atg + (aa_pos - 1) * 3
            codon = seq[start : start + 3]
            if len(codon) < 3 or str(Seq(codon).translate()) != old:
                ok = False
                break
        if ok:
            found.append(atg)
        pos = atg + 1
    return found

def choose_orf_start(seq, mutations, orf_start=None):
    if orf_start is not None:
        if orf_start < 0 or orf_start >= len(seq):
            raise ValueError(f"orf_start {orf_start} is outside the sequence (length {len(seq)})")
        return orf_start

    found = find_orf_candidates(seq, mutations)
    if len(found) == 0:
        raise ValueError("no start codon matches these mutations. check the mutation labels or supply --orf-start")
    if len(found) > 1:
        raise ValueError(f"{len(found)} start codons match these mutations (at {found}); supply --orf-start to choose one")
    return found[0]

def make_mutant(seq, label, orf_start):
    seq = seq.upper()
    old_aa, aa_pos, new_aa = parse_label(label)
    codon_start = orf_start + (aa_pos - 1) * 3
    old_codon = seq[codon_start : codon_start + 3]
    actual_aa = str(Seq(old_codon).translate())
    if actual_aa != old_aa:
        raise ValueError(f"label says {old_aa} at {aa_pos}, but sequence has {actual_aa}")
    mutant, new_codon = mutate_codon(seq, orf_start, aa_pos, new_aa)
    return mutant, orf_start, old_codon, new_codon

def make_mutants(seq, text, orf_start=None):
    seq = seq.upper()
    orf_start = choose_orf_start(seq, parse_labels(text), orf_start)
    changes = []
    for old, pos, new in parse_labels(text):
        seq, orf_start, old_codon, new_codon = make_mutant(seq, f"{old}{pos}{new}", orf_start)
        changes.append((old, pos, new, old_codon, new_codon))
    return seq, orf_start, changes

def design_all(original, mutant, near=700, far=1000, retries=3, tm_lo=48, tm_hi=54):
    diffs = mismatches(original, mutant)
    first_mut = min(diffs)
    last_mut = max(diffs)
    bc = design_bc(mutant, original, first_mut, last_mut, tm_lo, tm_hi)
    enzymes = load_enzymes()
    for attempt in range(retries + 1):
        a_cands, d_cands = design_ad(mutant, bc["b_start"], bc["c_end"], enzymes, PREFERRED, near, far, tm_lo, tm_hi)
        if a_cands and d_cands:
            break
        near = near // 2
        far = far + 500
    else:
        raise ValueError("no flanking primer candidates, even after widening the window")
    return {"bc": bc, "a": a_cands[0], "d": d_cands[0], "a_cands": a_cands, "d_cands": d_cands, "window": (near, far), "widened": attempt}

def check_all(original, mutant, design, orf_start, label):
    expected = {pos: new for old, pos, new in parse_labels(label)}
    a_start = design["a"]["start"]
    d_end   = design["d"]["end"]
    bc      = design["bc"]
    if a_start > orf_start:
        raise ValueError("primer A starts inside the ORF; pick a different A candidate")
    assembled = assemble(mutant, a_start, d_end, bc["ov_start"], bc["ov_end"])
    offset = orf_start - a_start
    orig_protein = translate_orf(original[a_start:d_end],offset)
    new_protein = translate_orf(assembled, offset)
    ok, problems = verify_mutations(orig_protein, new_protein, expected)
    return assembled, ok, problems

def neb_line(enzyme):
    info = NEB_CATALOG.get(enzyme)
    if info is None:
        return None
    text = f"NEB {info['cat']}"
    if info["hf"]:
        text += f", HF version {info['hf']}"
    if info["note"]:
        text += f" ({info['note']})"
    return text

def find_residues(seq, orf_start, aa):
    protein = translate_orf(seq, orf_start)
    hits = []
    for i, letter in enumerate(protein):
        if letter == aa.upper():
            codon_start = orf_start + i * 3
            codon = seq[codon_start:codon_start + 3]
            hits.append((i + 1, codon))
    return hits

def feasible_positions(seq, orf_start, from_aa, to_aa, near=700, far=1000, reach=10, tm_lo=48, tm_hi=54):
    working = []
    failing = []
    for pos, codon in find_residues(seq, orf_start, from_aa):
        label = f"{from_aa.upper()}{pos}{to_aa.upper()}"
        try:
            report = run(seq, label, near, far, reach, 0, orf_start, tm_lo, tm_hi, quiet=True)
        except ValueError as e:
            failing.append((pos, codon, str(e)))
            continue
        if not report["protein_check_passed"]:
            failing.append((pos, codon, "protein check failed"))
        else:
            working.append((pos, codon, report))
    return working, failing

def run(original, label, near=700, far=1000, reach=10, pick=0, orf_start=None, tm_lo=48, tm_hi=54, quiet=False):
    def say(*args):
        if not quiet:
            print(*args)
    original = original.upper()
    enzymes = load_enzymes()
    aa_pos = parse_labels(label)[0][1]
    mutant, orf_start, done = make_mutants(original, label, orf_start)
    options = list_diagnostics(original, mutant, orf_start, aa_pos, enzymes, reach)
    if options and pick >= len(options):
        raise ValueError(f"--pick {pick}, but there are only {len(options)} options")
    if options:
        mutant, clean, swap = options[pick][2], options[pick][3], options[pick][4]
        swaps = [swap] if swap else []
    else:
        clean, swaps = [], []
    design = design_all(original, mutant, near, far, tm_lo=tm_lo, tm_hi=tm_hi)
    assembled, ok, problems = check_all(original, mutant, design, orf_start, label)
    bc = design["bc"]
    for old, pos, new, old_codon, new_codon in done:
        say(f"mutation: {old}{pos}{new}   codon {old_codon} -> {new_codon}")
    for pos, old, alt in swaps:
        say(f"silent change: codon {pos}  {old} -> {alt}  (protein unchanged)")
    say(f"primer A ({design['a']['enzyme']}): {design['a']['primer']}  Tm {design['a']['tm']}")
    neb_a = neb_line(design['a']['enzyme'])
    if neb_a:
        say(f"    {neb_a}")
    if design["a"]["extended"]:
        say("    (extended Tm: 3' base is A/T)")
    say(f"primer B: {bc['primer_b']}  Tm {bc['tm_b']}")
    say(f"primer C: {bc['primer_c']}  Tm {bc['tm_c']}")
    say(f"primer D ({design['d']['enzyme']}): {design['d']['primer']}  Tm {design['d']['tm']}")
    neb_d = neb_line(design['d']['enzyme'])
    if neb_d:
        say(f"    {neb_d}")
    if design["d"]["extended"]:
        say("    (extended Tm: 3' base is A/T-)")
    if design["widened"]:
        say(f"note: search window widened {design['widened']}x, now {design['window'][0]}-{design['window'][1]} bp")
    say(f"assembled product: {len(assembled)} bp")
    a_start, d_end = design["a"]["start"], design["d"]["end"]
    ab_len = bc["ov_end"] - a_start
    cd_len = d_end - bc["ov_start"]
    say(f"fragment AB: {ab_len} bp   Fragment CD: {cd_len} bp")
    say(f"overlap: {bc['ov_end'] - bc['ov_start']} bp")
    say("protein check:", "PASS" if ok else f"FAIL {problems}")
    report = {
        "mutations": [f"{old}{pos}{new}" for old, pos, new, oc, nc in done],
        "silent_changes": [{"codon": p, "from": o, "to": a} for p, o, a in swaps],
        "primer_A": {"enzyme": design["a"]["enzyme"], "sequence": design["a"]["primer"], "tm": design["a"]["tm"]},
        "primer_B": {"sequence": bc["primer_b"], "tm": bc["tm_b"]},
        "primer_C": {"sequence": bc["primer_c"], "tm": bc["tm_c"]},
        "primer_D": {"enzyme": design["d"]["enzyme"], "sequence": design["d"]["primer"], "tm": design["d"]["tm"]},
        "assembled_bp": len(assembled),
        "protein_check_passed": ok,
        "diagnostic_enzymes": clean,
    }
    if not clean:
        say("no clean diagnostic enzyme found")
        return report
    a_start, d_end = design["a"]["start"], design["d"]["end"]
    say("diagnostic enzymes:", ", ".join(clean))
    say("diagnostic options (use --pick N to choose):")
    for i, o in enumerate(options[:5]):
        if o[4] is None:
            what = "mutation alone"
        else:
            what = f"silent codon {o[4][0]} {o[4][1]}->{o[4][2]}"
        marker = "*" if i == pick else " "
        say(f"  {marker}{i}: {what}  ->  {', '.join(o[3][:4])}")
    name = clean[0]
    pattern = enzymes[name]
    before = len(find_both(original[a_start:d_end], pattern))
    passed, b, a = verify_site(original[a_start:d_end], assembled, pattern, before == 0)
    say(f"{name}: sites {b} -> {a}", "PASS" if passed else "FAIL")
    return report

def silent_options(mutant, orf_start, aa_pos, reach=3):
    options = []
    for pos in range(aa_pos - reach, aa_pos + reach + 1):
        if pos < 1 or pos == aa_pos:
            continue
        start = orf_start + (pos - 1) * 3
        codon = mutant[start : start + 3]
        if len(codon) < 3:
            continue
        aa = str(Seq(codon).translate())
        if aa == "*":
            continue
        for alt in codons_for(aa):
            if alt == codon:
                continue
            new_seq = codon_swap(mutant, orf_start, pos, alt)
            options.append((new_seq, pos, codon, alt))
    return options

def list_diagnostics(original, mutant, orf_start, aa_pos, enzymes, reach=10):
    before = site_counts(original, enzymes)
    options = []
    clean = clean_from_counts(before, site_counts(mutant, enzymes))
    if clean:
        options.append((0, 0, mutant, clean, None))
    for new_seq, pos, old_codon, alt in silent_options(mutant, orf_start, aa_pos, reach):
        clean = clean_from_counts(before, site_counts(new_seq, enzymes))
        if clean:
            changes = num_diffs(old_codon, alt)
            options.append((changes, abs(pos - aa_pos), new_seq, clean, (pos, old_codon, alt)))
    options.sort(key=lambda o: (o[0], o[1]))
    return options

def find_diagnostic(original, mutant, orf_start, aa_pos, enzymes, reach=10, pick=0):
    options = list_diagnostics(original, mutant, orf_start, aa_pos, enzymes, reach)
    if not options:
        return mutant, [], []
    best = options[pick]
    swaps = [best[4]] if best[4] else []
    return best[2], best[3], swaps

