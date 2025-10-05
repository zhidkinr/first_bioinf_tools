# first_bioinf_tool

**first_bioinf_tool** is a tool for working with nucleotide sequences.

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

## Program functionality

The program implements two functions:

`run_dna_rna_tools('seq1', 'seq2', ..., 'operation_name')` - implements work with nucleotide sequences. 
It accepts an unlimited number of strings with nucleotide sequences as input. 
But the last one should contain information about the `operation_name` being performed:

- `is_nucleic_acid` - returns the Boolean result of checking the sequence
- `transcribe` — returns the transcribed sequence
- `reverse` — returns the expanded sequence
- `complement` — returns the complementary sequence
- `reverse_complement` — returns the reverse complementary sequence

`filter_fastq(seqs, gc_bounds, length_bounds, quality_threshold)` - implements work with nucleotide sequences in the fastq-format:

- `seqs` - is a dictionary consisting of fastq sequences with the structure: the key is the sequence name, the value is a tuple of two strings: sequence and quality.
- `gc_bounds` - is an interval of GC-content (in percent) for filtering (default is `(0, 100)`). If set as a single number, it defines the upper bound.
- `length_bounds` - is an interval of length for filtering (default is `(0, 2**32)`). If set as a single number, it defines the upper bound.
- `quality_threshold` - is a threshold of mean quality (phred33 scale) (default is `0`).

## Examples of work

Examples of `run_dna_rna_tools` work:

~~~python
run_dna_rna_tools('TTUU', 'is_nucleic_acid') # False
run_dna_rna_tools('ATG', 'transcribe') # 'AUG'
run_dna_rna_tools('ATG', 'reverse') # 'GTA'
run_dna_rna_tools('AtG', 'complement') # 'TaC'
run_dna_rna_tools('ATg', 'reverse_complement') # 'cAT'
run_dna_rna_tools('ATG', 'aT', 'reverse') # ['GTA', 'Ta']
~~~

Examples of `filter_fastq` work:

~~~python
filter_fastq({
				# 'name' : ('sequence', 'quality')
				'@name1': ('ATGC', '????'),
				'@name2': ('A', '!'),
				'@name3': ('GCGC', '@@@@')				
			}, gc_bounds = (51, 100))

# output 	{
				'@name3': ('GCGC', '@@@@')
			}
			
filter_fastq({
				# 'name' : ('sequence', 'quality')
				'@name1': ('ATGC', '????'),
				'@name2': ('A', '!'),
				'@name3': ('GCGC', '@@@@')				
			}, length_bounds = (4))

# output 	{
				'@name1': ('ATGC', '????'),
				'@name3': ('GCGC', '@@@@')
			}
			
filter_fastq({
				# 'name' : ('sequence', 'quality')
				'@name1': ('ATGC', '????'),
				'@name2': ('A', '@'),
				'@name3': ('GCGC', '!!!!')				
			}, quality_threshold = (30))

# output 	{
				'@name1': ('ATGC', '????'),
				'@name2': ('A', '@')
			}			
~~~

