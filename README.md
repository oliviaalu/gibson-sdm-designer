# Gibson SDM Primer Designer

A command-line Python tool for designing primers for Gibson assembly-based site-directed mutagenesis from a plasmid FASTA sequence.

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

Keep the project's `.py` files together. You can store your FASTA file elsewhere; provide its path when running the program.

## How to use

Design primers for one substitution:

``` bash
python3 sdm_design.py KCNQ1_cleaned.fasta K13E --orf-start 1500
```

Design primers for multiple substitutions:

``` bash
python3 sdm_design.py KCNQ1_cleaned.fasta K13E,R20K --orf-start 1500
```

Search for positions where a substitution can be designed:

``` bash
python3 sdm_design.py KCNQ1_cleaned.fasta --find KE --orf-start 1500
```

Show unsuccessful positions and the reasons they could not be designed:

``` bash
python3 sdm_design.py KCNQ1_cleaned.fasta --find KE --orf-start 1500 --show-all
```

Save a design report as JSON:

``` bash
python3 sdm_design.py KCNQ1_cleaned.fasta K13E --orf-start 1500 --json results.json
```

Replace the example file, mutation labels, and ORF position with the values for your sequence. Mutation labels use the one-letter amino-acid code and residue number. If more than one possible start codon matches the requested mutation, specify `--orf-start`. The position is a zero-based nucleotide index in the FASTA sequence.

## What the program does

1.  Identifies the coding sequence by checking candidate start codons against the requested original amino acids
2.  Selects replacement codons, initially favoring the fewest nucleotide changes
3.  Designs overlapping internal primers B and C and estimates their melting temperatures with the Wallace rule
4.  Searches the flanking sequence for restriction sites that can be used to design primers A and D
5.  Searches nearby synonymous codons for silent changes that may create or remove diagnostic restriction sites
6.  Reconstructs the expected assembled sequence in silico and checks that translation contains the requested substitutions without additional amino-acid changes
   
## Options

| Option | Default | Purpose |
|---|---:|---|
| `--orf-start` | Automatic | Specify the zero-based nucleotide position of the coding sequence start |
| `--near` | `700` | Inner distance from the mutation region for the initial restriction-site search window |
| `--far` | `1000` | Outer distance from the mutation region for the initial restriction-site search window |
| `--reach` | `10` | Number of amino acids on either side of the mutation to search for silent changes |
| `--pick` | `0` | Choose a diagnostic design option |
| `--tm-min` | `48` | Minimum primer Tm in °C |
| `--tm-max` | `54` | Maximum primer Tm in °C |
| `--json` | — | Saves the results to a JSON file |
| `--find` | — | Searches for designable substitutions, such as `KE` |
| `--show-all` | Off | With `--find`, shows positions that could not be designed and why |

If the initial search does not find suitable flanking restriction sites, the program widens its search windows and retries.

## Project files

 `sdm_design.py` - main command line interface 
 `pipeline.py` - runs the complete primer design workflow 
 `codon_utils.py` - handles codon selection and mutations 
 `primer_bc.py` - designs primers B and C 
 `primer_ad.py` - designs primers A and D 
 `restriction_utils.py` - finds and compares restriction sites 
 `tm_utils.py` - calculates approximate primer Tm 
 `assembly.py` - simulates assembly and checks the protein sequence 
 `neb_catalog.py` - stores preferred enzymes and NEB catalog information 

## Output

A design report includes the A--D primer sequences, estimated Tm values, relevant restriction enzymes, fragment and overlap lengths, any silent codon changes, and the result of the protein-sequence check. The JSON report contains the structured design results.

## Limitations

-   The sequence is treated as linear, as circular plasmid boundaries are not handled
-   Primer A must be upstream of the coding sequence
-   If multiple start codons match the requested amino-acid sequence, `--orf-start` is required
-   Tm estimates use the Wallace rule and are approximate.
-   The assembly and protein checks are only **predictions**
