import os

def convert_multiline_fasta_to_oneline(input_fasta = "input.fasta", output_fasta = "output.fasta"):
    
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
                output_file.write(line.replace("\n", ""))
