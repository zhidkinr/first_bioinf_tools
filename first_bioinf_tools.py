import os
from abc import ABC, abstractmethod


class BiologicalSequence(ABC):
    
    def __init__(self, sequence):
        self.sequence = sequence
        if not self.check_alphabet():
            raise ValueError(f"Error in sequence")

    def __len__(self):
        return len(self.sequence)

    def __getitem__(self, index):
        result = self.sequence[index]
        return self.__class__(result)

    def __str__(self):
        return self.sequence

    @abstractmethod
    def check_alphabet(self):
        pass

        
class NucleicAcidSequence(BiologicalSequence):
    
    COMPLEMENT_MAP = {}

    def check_alphabet(self):
        for nucl in self.sequence.upper():
            if nucl not in self.COMPLEMENT_MAP:
                return False
        return True

    def complement(self):
        comp_seq = ""
        
        for nucleotide in self.sequence:
            upper_nuc = nucleotide.upper()
            comp_nuc = self.COMPLEMENT_MAP[upper_nuc]
            if nucleotide.islower():
                comp_nuc = comp_nuc.lower()
            comp_seq = comp_seq + comp_nuc
        
        return self.__class__(comp_seq)

    def reverse(self):
        return self.__class__(self.sequence[::-1])

    def reverse_complement(self):
        return self.complement().reverse()


class DNASequence(NucleicAcidSequence):
    
    COMPLEMENT_MAP = {"A": "T",
                      "T": "A",
                      "C": "G",
                      "G": "C"}

    def transcribe(self):
        rna_seq = self.sequence.replace("T", "U").replace("t", "u")
        return RNASequence(rna_seq)


class RNASequence(NucleicAcidSequence):
    
    COMPLEMENT_MAP = {"A": "U",
                      "U": "A",
                      "C": "G",
                      "G": "C"}


class AminoAcidSequence(BiologicalSequence):

    AMINO_ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")

    def check_alphabet(self):
        return (set(self.sequence.upper()) <= self.AMINO_ALPHABET)

    def get_molecular_weight(self):
        weight = len(self.sequence) * 110
        return weight


# ==================================================================================================== #
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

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








import add_modules.fastq as fastq
import add_modules.rna_dna as rna_dna

def run_dna_rna_tools(*sequences: str):
    
    """
    
    The function allows you to perform basic operations with nucleotide sequences.
    
    Arguments:
    sequences - Strings of nucleotide sequences, the last one MUST BE the name* of the operation being performed: str
    
    *Names of performing operations:
        'is_nucleic_acid' - determines whether a given string is a nucleotide sequence
        'transcribe' - transcribes the input sequence in the same direction
        'reverse' - reverses the input sequence in the same direction
        'complement' - generates a complementary sequence based on the input sequence in the same direction
        'reverse_complement' - generates a complementary sequence based on the input sequence in the opposite direction
    
    Returns str.
    
    """
    
    # Saving sequences and the function name
    *sequences, function = sequences
    
    dict_functions = {
    "is_nucleic_acid": rna_dna.is_nucleic_acid,
    "transcribe": rna_dna.transcribe,
    "reverse": rna_dna.reverse,
    "complement": rna_dna.complement,
    "reverse_complement": rna_dna.reverse_complement
    }
    
    output = list()
    num_of_seq = 0
    
    # Choosing the right function and saving its results
    for sequence in sequences:
        num_of_seq += 1
        if dict_functions[function](sequence) == None:
            print(f"Error in {num_of_seq} sequence :{sequence}")
        else:
            output.append(dict_functions[function](sequence))
    
    # Return output
    if len(output) == 1:
        return output[0]
    else:
        return output

def filter_fastq(input_fastq: str, output_fastq: str, gc_bounds: int | tuple=(0, 100), length_bounds: int | tuple=(0, 2**32), quality_threshold: int=0):
    
    """
    
    The function allows you to filter reads by GC-content, length, and average quality.
    
    Arguments:    
    input_fastq - The path to input FASTQ-file: str.
    output_fastq - The path to output FASTQ-file: str.
    gc_bounds - An interval of GC-content (in percent) for filtering (default is `(0, 100)`); if set as a single number, it defines the upper bound: int \ tuple.
    length_bounds - An interval of length for filtering (default is `(0, 2**32)`); if set as a single number, it defines the upper bound: int \ tuple.
    quality_threshold - A threshold of mean quality (phred33 scale) (default is `0`): int.
    
    """
    
    seq = {}
    number_read = 0
    end_file = False
    if isinstance(gc_bounds, (int, float)):
        gc_bounds = (0, gc_bounds)
    if isinstance(length_bounds, (int, float)):
        length_bounds = (0, length_bounds)
    
    while not end_file:
        seq, end_file = fastq.fastq_read(input_fastq, number_read)
        
        for name, (sequence, quality) in seq.items():
        
            if (fastq.gc_counting(sequence, gc_bounds[0], gc_bounds[1])) and (fastq.length_counting(sequence, length_bounds[0], length_bounds[1])) and (fastq.quality_counting(quality, quality_threshold)):
                fastq.fastq_write(output_fastq, name, sequence, quality)
        
        number_read += 1
    
    return


import os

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


import os

def gc_counting(sequence: str, gc_bounds_min: int | float, gc_bounds_max: int | float):
    
    """
    
    The function determines whether the sequence is within the specified limits of GC-content
    
    Arguments:
    sequence - A sequence to filter out: str
    gc_bounds_min - Minimum GC-content of sequence: int | float
    gc_bounds_max - Maximum GC-content of sequence: int | float
    
    Returns bool.
    
    """
    
    sequence = sequence.upper()
    
    count_gc = (sequence.count('G') + sequence.count('C')) * 100 / len(sequence)

    return (gc_bounds_min <= count_gc <= gc_bounds_max)


def length_counting(sequence: str, length_bounds_min: int, length_bounds_max: int):
    
    """
    
    The function determines whether the sequence is within the specified limits of length
    
    Arguments:
    sequence - A sequence to filter out: str
    length_bounds_min - Minimum sequence length: int
    length_bounds_max - Maximum sequence length: int
    
    Returns bool.
    
    """
    
    return (length_bounds_min <= len(sequence) <= length_bounds_max)


def quality_counting(quality: str, quality_threshold: int | float):
    
    """
    
    The function determines whether mean quality of sequence is greater than the specified limit of quality (phred33)
    
    Arguments:
    quality - A sequence to filter out: str
    quality_threshold - Minimum mean quality of sequence: int | float
    
    Returns bool.
    
    """
    
    mean_quality = 0
    
    for index in range(len(quality)):
        mean_quality += (ord(quality[index]) - 33)
        
    mean_quality /= len(quality)
    
    return (mean_quality >= quality_threshold)


def fastq_read(input_fastq: str, number_read: int):
    
    """
    
    The function allows to read information on a single read from FASTQ-file.
    
    Arguments:
    input_fastq - The path to input FASTQ-file: str.
    number_read - The number of read number to be extracted from FASTQ-file: int.
    
    Returns dict, bool.
    
    """
    
    name = ""
    sequence = ""
    quality = ""
    end_file = False
    full_read = {}
    
    with open(input_fastq, 'r') as fastq_file:
        for i in range(0, number_read * 4):
            fastq_file.readline()
            
        name = fastq_file.readline()
        
        if not (name == ""):
            sequence = fastq_file.readline()
            fastq_file.readline()
            quality = fastq_file.readline()
            full_read[name.replace("\n", "")] = (sequence.replace("\n", ""), quality.replace("\n", ""))
        else:
            end_file = True
            
    return full_read, end_file

def fastq_write(output_fastq: str, name: str, sequence: str, quality: str):
    
    """
    
    The function allows to write information on a single read to FASTQ-file.
    
    Arguments:
    output_fastq - The path to output FASTQ-file: str.
    name - Name of read number to be written to FASTQ-file: str.
    sequence - Nucleotide sequence of read to be written to FASTQ-file: str.
    quality - Quality sequence of read to be written to FASTQ-file: str.
    
    """
    
    if not(os.path.isdir("filtered")):
        os.makedirs("filtered")    
    
    output_fastq_in_dir = os.path.join("filtered", output_fastq)
    
    with open(output_fastq_in_dir, 'a') as fastq_file:
        fastq_file.write(name + "\n")
        fastq_file.write(sequence + "\n")
        fastq_file.write(name.replace('@', '+') + "\n")
        fastq_file.write(quality + "\n")


def is_nucleic_acid(sequence: str):
    
    """
    
    The function determines whether a given string is a nucleotide sequence
    
    Arguments:
    sequence - A string of a nucleotide sequence: str
    
    Returns bool.
    
    """
    
    sequence = sequence.upper()

    set_chars = set(sequence)
    set_nucls = set("ATGCU")
    set_prohib_nucls = set("TU")

    is_nucl = (set_chars <= set_nucls) and not(set_prohib_nucls <= set_chars)
        
    return is_nucl


def transcribe(sequence: str):
    
    """
    
    The function transcribes the input sequence in the same direction
    
    Arguments:
    sequence - A string of a nucleotide sequence: str
    
    Returns str.
    
    """
    
    if is_nucleic_acid(sequence):

        sequence = sequence.replace("T", "U")
        sequence = sequence.replace("t", "u")
        return sequence

    else:
        return None


def reverse(sequence: str):
    
    """
    
    The function reverses the input sequence in the same direction
    
    Arguments:
    sequence - A string of a nucleotide sequence: str
    
    Returns str.
    
    """
    
    if is_nucleic_acid(sequence):      
        return sequence[::-1]      
    else:
        return None


def complement(sequence: str):
    
    """
    
    The function generates a complementary sequence based on the input sequence in the same direction
    
    Arguments:
    sequence - A string of a nucleotide sequence: str
    
    Returns str.
    
    """

    comp_sequence = str()

    if is_nucleic_acid(sequence):
        if ("T" in sequence) or ("t" in sequence):
            comp_rule = {
            "A": "T",
            "T": "A",
            "C": "G",
            "G": "C",
            "a": "t",
            "t": "a",
            "c": "g",
            "g": "c",}
        else:
            comp_rule = {
            "A": "U",
            "U": "A",
            "C": "G",
            "G": "C",
            "a": "u",
            "u": "a",
            "c": "g",
            "g": "c",}
        
        for nucleotide in sequence:
            comp_sequence += comp_rule[nucleotide]

        return comp_sequence

    else:
        return None


def reverse_complement(sequence: str):
    
    """
    
    The function generates a complementary sequence based on the input sequence in the opposite direction
    
    Arguments:
    sequence - A string of a nucleotide sequence: str
    
    Returns str.
    
    """

    if is_nucleic_acid(sequence):
        return complement(reverse(sequence))
    else:
        return None

