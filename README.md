# Gibson SDM Primer Designer

A Python tool that designs primers for Gibson assembly-based site-directed mutagenesis from a plasmid FASTA file and an amino acid mutation.

## What it does

- Reads a plasmid DNA sequence from a FASTA file
- Creates the requested amino-acid mutation (for example, `K13E`)
- Designs four primers (A, B, C, and D)
- Searches for useful restriction-enzyme sites
- Estimates primer melting temperatures (Tm)
- Simulates Gibson assembly and checks the resulting protein sequence
- Can save the results as a JSON file

## Requirements

- Python 3
- Biopython

Install Biopython:

```bash
python3 -m pip install biopython
```

Keep all project `.py` files in the same directory. Import or copy your FASTA file into that same folder before running the program.

## How to use

Place your FASTA file in the same folder as the project `.py` files. The filename can be anything, `KCNQ1_cleaned.fasta` is just the name used in the example commands below. To use your file, simply replace `KCNQ1_cleaned.fasta` with your file name.

Design primers for the example KCNQ1 mutation:

```bash
python3 sdm_design.py KCNQ1_cleaned.fasta K13E --orf-start 1500
```

Search for lysine-to-glutamic-acid substitutions:

```bash
python3 sdm_design.py KCNQ1_cleaned.fasta --find KE --orf-start 1500
```

Save the results as a JSON file:

```bash
python3 sdm_design.py KCNQ1_cleaned.fasta K13E --orf-start 1500 --json results.json
```

Replace the example mutation with the amino-acid substitution you want to make. The `--orf-start` value should match the start of the coding sequence in your FASTA file.

## Project files

| File | Purpose |
|---|---|
| `sdm_design.py` | main command line interface |
| `pipeline.py` | runs the complete primer design workflow |
| `codon_utils.py` | handles codon selection and mutations |
| `primer_bc.py` | designs primers B and C |
| `primer_ad.py` | designs primers A and D |
| `restriction_utils.py` | finds and compares restriction sites |
| `tm_utils.py` | calculates approximate primer Tm |
| `assembly.py` | simulates assembly and checks the protein sequence |
| `neb_catalog.py` | stores preferred enzymes and NEB catalog information |

## Options

| Option | Default | Purpose |
|---|---:|---|
| `--orf-start` | Automatic | Starting nucleotide position of the ORF in the FASTA sequence (numbered starting at 0) |
| `--near` | `700` | Inner distance from the mutation region for the initial restriction-site search window |
| `--far` | `1000` | Outer distance from the mutation region for the initial restriction-site search window |
| `--reach` | `10` | Number of amino acids on either side of the mutation to search for silent changes |
| `--pick` | `0` | Selects which diagnostic option to use |
| `--tm-min` | `48` | Minimum primer Tm in °C |
| `--tm-max` | `54` | Maximum primer Tm in °C |
| `--json` | — | Saves the results to a JSON file |
| `--find` | — | Searches for designable substitutions, such as `KE` |
| `--show-all` | Off | With `--find`, shows positions that could not be designed and why |

If no suitable restriction sites are found, the program automatically widens the search window and retries.

## Output

The program reports:

- Primer sequences and estimated Tm values
- Restriction enzymes associated with primers A and D
- Fragment and overlap lengths
- Any silent codon changes used for diagnostic restriction sites
- Whether the predicted assembled protein passes the sequence check

## Limitations

- The program treats the plasmid as a straight DNA sequence, and primer A must sit upstream of the ORF
- On this KCNQ1 plasmid, mutations beyond approximately amino acid 424 cannot currently be designed because suitable flanking restriction sites fall outside the search window
- If more than one ATG matches the mutation labels, `--orf-start` must be provided to identify the correct ORF
- Tm values use the Wallace rule, which is an approximation. The protein check is an in-silico verification and does not guarantee experimental success