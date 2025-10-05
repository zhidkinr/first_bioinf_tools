def gc_counting(filtering_seqs, gc_bounds_min, gc_bounds_max):
    """

    Filters the dictionary with sequences by GC content

    Arguments:
    filtering_seqs - A dictionary with sequences to filter out: dict
    gc_bounds_min - Minimum GC-content of sequence: int \ float
    gc_bounds_max - Maximum GC-content of sequence: int \ float

    Returns dict.

    """

    filtered_seqs = {}

    for seq in filtering_seqs:

        count_gc = (
            (filtering_seqs[seq][0].count("G") + filtering_seqs[seq][0].count("C"))
            * 100
            / len(filtering_seqs[seq][0])
        )

        if gc_bounds_min <= count_gc <= gc_bounds_max:
            filtered_seqs[seq] = filtering_seqs[seq]

    return filtered_seqs


def length_counting(filtering_seqs, length_bounds_min, length_bounds_max):
    """

    Filters the dictionary with sequences by GC length

    Arguments:
    filtering_seqs - A dictionary with sequences to filter out: dict
    length_bounds_min - Minimum sequence length: int
    length_bounds_max - Maximum sequence length: int

    Returns dict.

    """

    filtered_seqs = {}

    for seq in filtering_seqs:

        if length_bounds_min <= len(filtering_seqs[seq][0]) <= length_bounds_max:
            filtered_seqs[seq] = filtering_seqs[seq]

    return filtered_seqs


def quality_counting(filtering_seqs, quality_threshold):
    """

    Filters the dictionary with sequences by mean quality (phred33) of sequence

    Arguments:
    filtering_seqs - A dictionary with sequences to filter out: dict
    quality_threshold - Minimum mean quality of sequence: int \ float

    Returns dict.

    """

    filtered_seqs = {}

    for seq in filtering_seqs:

        quality = 0

        for index in range(len(filtering_seqs[seq][1])):
            quality += ord(filtering_seqs[seq][1][index]) - 33

        quality /= len(filtering_seqs[seq][1])

        if quality >= quality_threshold:
            filtered_seqs[seq] = filtering_seqs[seq]

    return filtered_seqs
