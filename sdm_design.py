import argparse
from pipeline import run, feasible_positions
import json
import sys

def read_fasta(path):
    seq = ""
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                continue
            seq += line
    return seq.upper()

def main():
    parser = argparse.ArgumentParser(description="Design Gibson SDM primers")
    parser.add_argument("fasta", help="FASTA file with the plasmid sequence")
    parser.add_argument("mutation", nargs="?", help="amino acid change, e.g. K15E")
    parser.add_argument("--near", type=int, default=700)
    parser.add_argument("--far", type=int, default=1000)
    parser.add_argument("--reach", type=int, default=10)
    parser.add_argument("--pick", type=int, default=0)
    parser.add_argument("--json", help="also save the results to this file")
    parser.add_argument("--orf-start", type=int, default=None)
    parser.add_argument("--find", help="amino acid change to search for, e.g. KE")
    parser.add_argument("--show-all", action="store_true", help="with --find, also list failing positions and why")
    parser.add_argument("--tm-min", type=int, default=48)
    parser.add_argument("--tm-max", type=int, default=54)
    args = parser.parse_args()
    if args.tm_min > args.tm_max:
        print("error: --tm-min must not be greater than --tm-max")
        sys.exit(1)
    seq = read_fasta(args.fasta)
    if args.find:
        if args.orf_start is None:
            print("error: --find needs --orf-start")
            sys.exit(1)
        if len(args.find) != 2:
            print("error: --find takes two letters, like KE")
            sys.exit(1)
        from_aa = args.find[0].upper()
        to_aa = args.find[-1].upper()
        working, failing = feasible_positions(seq, args.orf_start, from_aa, to_aa, args.near, args.far, args.reach, args.tm_min, args.tm_max)
        total = len(working) + len(failing)
        print(f"{from_aa}->{to_aa}: {len(working)} of {total} position(s) designable")
        for pos, codon, report in working:
            print(f"  {from_aa}{pos}  {codon}   python3 sdm_design.py {args.fasta} {from_aa}{pos}{to_aa} --orf-start {args.orf_start}")
        if args.show_all and failing:
            print(f"filtered out ({len(failing)}):")
            for pos, codon, reason in failing:
                print(f"{from_aa}{pos} {codon} {reason}")
        elif failing:
            print(f"{len(failing)} position(s) filtered out (use --show-all to see why)")
        return
    if args.mutation is None:
        print("error: give a mutation like K2E, or use --find")
        sys.exit(1)
    try:
        report = run(seq, args.mutation, args.near, args.far, args.reach, args.pick, args.orf_start, args.tm_min, args.tm_max)
    except ValueError as e:
        print(f"error: {e}")
        sys.exit(1)
    if args.json:
        with open(args.json, "w") as f:
            json.dump(report, f, indent=2)


if __name__ == "__main__":
    main()