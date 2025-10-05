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
