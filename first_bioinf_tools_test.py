import pytest
import os
from first_bioinf_tools import DNASequence, RNASequence, AminoAcidSequence, filter_fastq

def test_error_dict():
    with pytest.raises(ValueError):
        DNASequence("AAAAAAA!!!!!")

def test_file_writing():
    with open("test_in.fastq", "w") as f:
        f.write("@read\nATGC\n+\n!!!!")
    filter_fastq("test_in.fastq", "test_out.fastq")
    assert os.path.exists("filtered/test_out.fastq")

def test_transcribe():
    assert str(DNASequence("ATATAT").transcribe()) == "AUAUAU"

def test_dna_comp():
    assert str(DNASequence("ATGC").complement()) == "TACG"

def test_weight():
    assert AminoAcidSequence("AAAAAAA").get_molecular_weight() == 770

def test_len():
    assert len(DNASequence("ATGC")) == 4

def test_reverse():
    assert str(DNASequence("ATGC").reverse()) == "CGTA"

def test_rna_comp():
    assert str(RNASequence("AUGC").complement()) == "UACG"
