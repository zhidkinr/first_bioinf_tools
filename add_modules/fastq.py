def gc_counting(sequence, gc_bounds_min, gc_bounds_max):
    """

    The function determines whether the sequence is within the specified limits of GC-content

    Arguments:
    sequence - A sequence to filter out: str
    gc_bounds_min - Minimum GC-content of sequence: int \ float
    gc_bounds_max - Maximum GC-content of sequence: int \ float

    Returns bool.

    """

    sequence = sequence.upper()

    count_gc = (sequence.count("G") + sequence.count("C")) * 100 / len(sequence)

    return gc_bounds_min <= count_gc <= gc_bounds_max


def length_counting(sequence, length_bounds_min, length_bounds_max):
    """

    The function determines whether the sequence is within the specified limits of length

    Arguments:
    sequence - A sequence to filter out: str
    length_bounds_min - Minimum sequence length: int
    length_bounds_max - Maximum sequence length: int

    Returns bool.

    """

    return length_bounds_min <= len(sequence) <= length_bounds_max


def quality_counting(quality, quality_threshold):
    """

    The function determines whether mean quality of sequence is greater than the specified limit of quality (phred33)

    Arguments:
    quality - A sequence to filter out: str
    quality_threshold - Minimum mean quality of sequence: int \ float

    Returns bool.

    """

    mean_quality = 0

    for index in range(len(quality)):
        mean_quality += ord(quality[index]) - 33

    mean_quality /= len(quality)

    return mean_quality >= quality_threshold
