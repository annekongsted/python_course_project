
def read_fasta(filename, protein_ids=None):
    """
    Reads a fasta file and returns a dictionary of sequences.

    If specific protein IDs are provided, only the sequences of these IDs
    are returned.

    Parameters:
        filename: path to the fasta file, a str.
        protein_ids: a list of protein IDs.

    Returns: dict with accession as keys and sequences as values.
    """
    protein_sequences = {}
    sequence_lines = []
    current_acc = None

    with open(filename, 'r') as infile:
        for line in infile:
            line = line.strip()
            if line.startswith(">"):
                # if there is a valid accession id (not none)
                # and not filtering (protein_ids is None)
                # or the accession is in the list of IDs filtered based on
                if current_acc and (
                    protein_ids is None or current_acc in protein_ids
                ):
                    # store the sequence in the dictionary
                    protein_sequences[current_acc] = "".join(sequence_lines)
                # start new entry
                current_acc = line[1:].split()[0]  # remove ">"
                sequence_lines = []
            elif current_acc:
                sequence_lines.append(line)
        # save the last sequence
        if current_acc and (protein_ids is None or current_acc in protein_ids):
            protein_sequences[current_acc] = "".join(sequence_lines)

    return protein_sequences


def write_fasta(sequences, output_file, line_length=60):
    """
    Writes a dictionary of sequences to a FASTA file.

    Parameters:
        sequences: dict with headers as keys and sequences as values.
        output_file: path to the output FASTA file, a string.
        line_length: Number of characters per line in the sequence
        (default: 60).
    """
    count = 0  # to check how many sequences are written to file

    with open(output_file, 'w') as outfile:
        for header, sequence in sequences.items():
            count += 1
            outfile.write(f">{header}\n")
            for i in range(0, len(sequence), line_length):
                outfile.write(sequence[i:i+line_length] + "\n")

    print(count, "sequences were saved in", output_file)


def combine_fasta_files(fasta_files, output_file):
    """
    Combines multiple fasta files into one fasta file.

    Parameters:
        fasta_files: list of paths to input fasta files.
        output_file: path to the output fasta file.
    """
    from linker_analysis import extract_cbm_tag

    with open(output_file, "w") as outfile:
        for fasta_file in fasta_files:
            cbm_tag = extract_cbm_tag(fasta_file)
            with open(fasta_file, "r") as infile:
                for line in infile:
                    if line.startswith(">"):
                        acc = line.strip()
                        if cbm_tag:
                            new_acc = f"{acc} | {cbm_tag}"
                            outfile.write(new_acc + "\n")
                    else:
                        outfile.write(line)

    print(f"Combined {len(fasta_files)} fasta files into {output_file}")
