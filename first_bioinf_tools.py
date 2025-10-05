from add_modules import fastq
from add_modules import rna_dna


def run_dna_rna_tools(*sequences):  # Choosing function

    function = sequences[-1]  # Saving function name

    output = list()

    # Choosing the right function and saving its results
    if function == "is_nucleic_acid":
        for sequence in sequences[:-1]:
            result = rna_dna.is_nucleic_acid(sequence)
            output.append(result)

    elif function == "transcribe":
        for sequence in sequences[:-1]:
            result = rna_dna.transcribe(sequence)
            output.append(result)

    elif function == "reverse":
        for sequence in sequences[:-1]:
            result = rna_dna.reverse(sequence)
            output.append(result)

    elif function == "complement":
        for sequence in sequences[:-1]:
            result = rna_dna.complement(sequence)
            output.append(result)

    elif function == "reverse_complement":
        for sequence in sequences[:-1]:
            result = rna_dna.reverse_complement(sequence)
            output.append(result)

    if len(output) == 1:  # Return output
        return output[0]
    else:
        return output


def filter_fastq(
    seqs, gc_bounds=(0, 100), length_bounds=(0, 2**32), quality_threshold=0
):

    filtered_seqs = {}

    if type(gc_bounds) == tuple:
        gc_bounds_min = gc_bounds[0]
        gc_bounds_max = gc_bounds[1]
    else:
        gc_bounds_min = 0
        gc_bounds_max = gc_bounds

    if type(length_bounds) == tuple:
        length_bounds_min = length_bounds[0]
        length_bounds_max = length_bounds[1]
    else:
        length_bounds_min = 0
        length_bounds_max = length_bounds

    filtered_seqs = fastq.gc_counting(seqs, gc_bounds_min, gc_bounds_max)

    filtered_seqs = fastq.length_counting(
        filtered_seqs, length_bounds_min, length_bounds_max
    )

    filtered_seqs = fastq.quality_counting(filtered_seqs, quality_threshold)

    return filtered_seqs
