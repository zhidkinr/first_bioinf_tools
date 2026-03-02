# first_bioinf_tool

**first_bioinf_tool** is a tool for working with nucleotide sequences and files.

Author:

*Zhidkin Roman*, SPbU, Saint-Petersburg, Russia.

## Installation

To work with the program, you can clone it from the repository:
~~~
git clone https://github.com/zhidkinr/first_bioinf_tools.git
~~~
To run the program, use the command:
~~~
python3 first_bioinf_tools.py
~~~
This version requires Biopython. Install it via `pip`:
~~~
pip install biopython
~~~

## Program functionality

# 1. Biological Sequences

The tool provides a hierarchy of classes to work with sequences as objects:  
- `DNASequence`: supports `complement()`, `reverse()`, `reverse_complement()`, and `transcribe()`.
- `RNASequence`: supports `complement()`, `reverse()`, and `reverse_complement()`.
- `AminoAcidSequence`: supports `get_molecular_weight()`.
All sequences support standard Python operations: `len()`, `indexing seq[0]`, `slicing seq[1:5]`, and `print()`.

# 2. File Processing

- `filter_fastq(input_fastq, output_fastq, gc_bounds, length_bounds, quality_threshold)`: filters FASTQ reads using Biopython.
- `convert_multiline_fasta_to_oneline(input_fasta, output_fasta)`: converts multiline format FASTA-file to a oneline format FASTA-file.
- `parse_blast_output(input_file, output_file)`: selects names of proteins closest to query protein and writes them to a new file in alphabetical order.

## Examples of work

Examples of `run_dna_rna_tools` work:

~~~python
# Create a DNA object
DNA = DNASequence("ATGC")

print(DNA)                  # ATGC
print(len(DNA))             # 4
print(DNA.complement())     # TAC
print(DNA.transcribe())     # RNASequence: AUGC

# Slicing returns a new object of the same class
fragment = DNA[0:2]
print(fragment)             # AT
print(type(fragment))       # DNASequence
~~~

Example of `filter_fastq` work:

~~~python
# Filter by GC-content (between 40% and 60%) and minimum quality 30
filter_fastq("input.fastq", "output.fastq", gc_bounds=(40, 60), quality_threshold=30)

# Input:
# @read1_ok (GC: 50%, Qual: 40)
# ATGCATGC
# +
# IIIIIIII
# @read2_low_gc (GC: 0%, Qual: 40)
# AAAAAAAA
# +
# IIIIIIII
# Output (в папке filtered/):
# @read1_ok
# ATGCATGC
# +
# IIIIIIII
~~~

Example of `convert_multiline_fasta_to_oneline` work:

~~~python
convert_multiline_fasta_to_oneline("multiline.fasta", "oneline.fasta")

# Input:
# >seq1
# ATGC
# TAAA
# Output:
# >seq1
# ATGCTAAA
~~~

Example of `parse_blast_output` work:

~~~python
parse_blast_output("blast_results.txt", "proteins.txt")
# Extracts names from the "Sequences producing significant alignments" section
# and saves them sorted alphabetically.
~~~

