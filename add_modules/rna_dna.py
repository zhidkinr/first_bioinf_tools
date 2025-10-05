def is_nucleic_acid(sequence):  # Checking the sequence

    sequence = sequence.upper()

    set_chars = set(sequence)
    set_nucls = set("ATGCU")
    set_prohib_nucls = set("TU")

    is_nucl = set_chars <= set_nucls
    exist_nucl = not (set_prohib_nucls <= set_chars)

    if is_nucl and exist_nucl:
        return True
    else:
        return False


def transcribe(sequence):  # Transcription function

    if is_nucleic_acid(sequence):

        sequence = sequence.replace("T", "U")
        sequence = sequence.replace("t", "u")
        return sequence

    else:
        return "Error in sequence"


def reverse(sequence):  # Reverse function

    if is_nucleic_acid(sequence):

        sequence = sequence[::-1]
        return sequence

    else:
        return "Error in sequence"


def complement(sequence):  # Complement function

    comp_rule = {
        "A": "T",
        "T": "A",
        "C": "G",
        "G": "C",
        "a": "t",
        "t": "a",
        "c": "g",
        "g": "c",
    }
    comp_sequence = str()

    if is_nucleic_acid(sequence):

        for i in sequence:
            comp_sequence += comp_rule[i]

        return comp_sequence

    else:
        return "Error in sequence"


def reverse_complement(sequence):  # Reverse and complement function

    rev_sequence = str()
    comp_rev_sequence = str()

    if is_nucleic_acid(sequence):
        rev_sequence = reverse(sequence)
        comp_rev_sequence = complement(rev_sequence)

        return comp_rev_sequence

    else:
        return "Error in sequence"
