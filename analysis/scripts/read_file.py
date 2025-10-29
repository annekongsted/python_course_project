
def read_protein_ids(filename):
    """
    Reads a file containing a list of protein IDs.
    Works on plain list or tab-separated file with header.

    Parameters:
        filename: path to the file containing protein IDs, a str.

    Returns: list of protein accession IDs.
    """
    protein_ids = []

    with open(filename, "r") as infile:
        first_line = infile.readline().strip()

        # check if the first line is a header - contains tabs
        if first_line.isalnum() is not True or " " in first_line or "\t" in first_line:
            # skip header line
            for line in infile:
                columns = line.strip().split("\t")
                protein_ids.append(columns[0])

        else:
            # process list with no header file
            protein_ids.append(first_line)
            for line in infile:
                protein_ids.append(line.strip())

    return protein_ids
