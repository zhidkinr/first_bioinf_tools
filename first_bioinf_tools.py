import os
from abc import ABC, abstractmethod
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
import argparse
import sys
from loguru import logger

class BiologicalSequence(ABC):
    """
    Abstract class for different biological sequences.
    """    
    def __init__(self, sequence):
        """Initialize object and check its alphabet."""
        self.sequence = sequence
        if not self.check_alphabet():
            raise ValueError(f"Error in sequence")

    def __len__(self):
        """Return the length of the sequence."""
        return len(self.sequence)

    def __getitem__(self, index):
        """Returns an object of the same class based on the index"""
        result = self.sequence[index]
        return self.__class__(result)

    def __str__(self):
        """Return the sequence as a string."""
        return self.sequence

    @abstractmethod
    def check_alphabet(self):
        """Abstract method to validate the sequence alphabet."""
        pass

        
class NucleicAcidSequence(BiologicalSequence):
    """
    Base class for nucleotide sequences.
    """
    COMPLEMENT_MAP = {}

    def check_alphabet(self):
        """Check if all characters are valid nucleotides."""
        for nucl in self.sequence.upper():
            if nucl not in self.COMPLEMENT_MAP:
                return False
        return True

    def complement(self):
        """Generate a complementary sequence."""
        comp_seq = ""
        
        for nucleotide in self.sequence:
            upper_nuc = nucleotide.upper()
            comp_nuc = self.COMPLEMENT_MAP[upper_nuc]
            if nucleotide.islower():
                comp_nuc = comp_nuc.lower()
            comp_seq = comp_seq + comp_nuc
        
        return self.__class__(comp_seq)

    def reverse(self):
        """Generate the reversed sequence."""
        return self.__class__(self.sequence[::-1])

    def reverse_complement(self):
        """Generate the reverse complementary sequence."""
        return self.complement().reverse()


class DNASequence(NucleicAcidSequence):
    """Class for DNA sequences."""
    COMPLEMENT_MAP = {"A": "T",
                      "T": "A",
                      "C": "G",
                      "G": "C"}

    def transcribe(self):
        """Transcribe DNA sequence to RNA sequence."""
        rna_seq = self.sequence.replace("T", "U").replace("t", "u")
        return RNASequence(rna_seq)


class RNASequence(NucleicAcidSequence):
    """Class for RNA sequences."""
    COMPLEMENT_MAP = {"A": "U",
                      "U": "A",
                      "C": "G",
                      "G": "C"}


class AminoAcidSequence(BiologicalSequence):
    """Class for AminoAcid sequences."""
    AMINO_ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")

    def check_alphabet(self):
        """Check if all characters are valid aminoacid."""
        return (set(self.sequence.upper()) <= self.AMINO_ALPHABET)

    def get_molecular_weight(self):
        """Calculate molecular weight of the protein."""
        return len(self.sequence) * 110


# ==================================================================================================== #


def filter_fastq(input_fastq: str, output_fastq: str, gc_bounds: int | tuple=(0, 100), length_bounds: int | tuple=(0, 2**32), quality_threshold: int=0):
    
    """
    
    The function allows you to filter reads by GC-content, length, and average quality.
    
    Arguments:    
    input_fastq - The path to input FASTQ-file: str.
    output_fastq - The path to output FASTQ-file: str.
    gc_bounds - An interval of GC-content (in percent) for filtering (default is `(0, 100)`); if set as a single number, it defines the upper bound: int or tuple.
    length_bounds - An interval of length for filtering (default is `(0, 2**32)`); if set as a single number, it defines the upper bound: int or tuple.
    quality_threshold - A threshold of mean quality (phred33 scale) (default is `0`): int.
    
    """
    
    if isinstance(gc_bounds, (int, float)):
        gc_bounds = (0, gc_bounds)
    if isinstance(length_bounds, (int, float)):
        length_bounds = (0, length_bounds)
    
    filtered_reads = []

    for read in SeqIO.parse(input_fastq, "fastq"):
        
        count_gc = gc_fraction(read.seq) * 100
        length = len(read.seq)
        mean_quality = sum(read.letter_annotations["phred_quality"]) / length

        if (gc_bounds[0] <= count_gc <= gc_bounds[1]) and (length_bounds[0] <= length <= length_bounds[1]) and (mean_quality >= quality_threshold):
            filtered_reads.append(read)

    if not os.path.exists("filtered"):
        os.makedirs("filtered")
    
    output_path = os.path.join("filtered", output_fastq)
    SeqIO.write(filtered_reads, output_path, "fastq")


# ==================================================================================================== #


def convert_multiline_fasta_to_oneline(input_fasta: str, output_fasta: str):
    
    """
    
    The function converts a multiline format FASTA-file to a oneline format FASTA-file

    Arguments:
    input_fasta - The path to input FASTA-file: str.
    output_fasta - The path to output FASTA-file: str.
    
    """
    
    with (open(input_fasta, "r") as input_file, open(output_fasta, "w") as output_file):
                
        first_read = input_file.readline()
        output_file.write(first_read)
        
        for line in input_file:
            if line.startswith(">"):
                output_file.write("\n")
                output_file.write(line)
            else:
                output_file.write(line.rstrip())


def parse_blast_output(input_file: str, output_file: str):
    
    """
    
    The function selects names of proteins closest to query protein and writes them to a new file in alphabetical order.

    Arguments:
    input_file - The path to input TXT-file: str.
    output_file - The path to output TXT-file: str.
    
    """
    
    names_proteins = list()
    
    with open(input_file, 'r') as input_txt, open(output_file, 'w') as output_txt:
        
        for line in input_txt:
            if line.startswith('Sequences producing significant alignments:'):
                end = input_txt.readline().find('Scientific')
                input_txt.readline()
                names_proteins.append(input_txt.readline()[:end] + "\n")
        
        names_proteins.sort()       
        
        for name in names_proteins:
            output_txt.write(name)

logger.remove()
logger.add("first_bioinf_tools.log", rotation="1 MB")
        
def main():
    parser = argparse.ArgumentParser()
    
    parser.add_argument("--input", "-i", required=True, help="Path to input FASTQ")
    parser.add_argument("--output", "-o", required=True, help="Path to output FASTQ")
    parser.add_argument("--min_gc", type=float, default=0, help="Minimum value of GC-content")
    parser.add_argument("--max_gc", type=float, default=100, help="Maximum value of GC-content")
    parser.add_argument("--min_len", type=int, default=0, help="Minimum length of sequences")
    parser.add_argument("--max_len", type=int, default=2**32, help="Maximum length of sequences")
    parser.add_argument("--quality", type=int, default=0, help="Quality threshold of sequences")

    args = parser.parse_args()

    logger.info(f"Running filtering file: {args.input}")

    try:
        filter_fastq(
            args.input,
            args.output, 
            gc_bounds=(args.min_gc, args.max_gc),
            length_bounds=(args.min_len, args.max_len),
            quality_threshold=args.quality)
        logger.info("Filtering finished successfully")
    except Exception as e:
        logger.error(f"Something gone wrong: {e}")
    
if __name__ == "__main__":
    main()
