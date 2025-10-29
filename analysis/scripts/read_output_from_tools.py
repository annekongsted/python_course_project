
def read_signalp_predictions(signalp_file, manual_cut_positions=None):
    """
    Reads SignalP prediction results and returns a dictionary of cut positions.
    Manual cut positions can be set.

    Parameters:
        signalp_file: Path to the SignalP results file.
        manual_cut_positions (dict): Optional dictionary of manually assigned
        cut positions.

    Returns: dict with mapping of protein IDs to cut positions (int or None).
    """
    signalp_data = {}
    manual_cut_positions = manual_cut_positions or {}

    with open(signalp_file, "r") as infile:
        for line in infile:
            if line.startswith("#"):
                continue # skips the line and goes to the next line

            parts = line.strip().split("\t")
            # only assign the first part of the protein id column to avoid differences between the protein_ids
            protein_id = parts[0].split()[0]

            if protein_id in manual_cut_positions:
                signalp_data[protein_id] = manual_cut_positions[protein_id]
                continue  # skip rest of the loop for proteins that already have a cut manually assigned

            if len(parts) == 9:
                cs_pos_info = parts[8]

            if protein_id not in manual_cut_positions:
                if cs_pos_info != "":  # lines with no signal peptide prediction are empty strings in the cs position column
                    cs_part = cs_pos_info.split(":")[1].strip()  # first pos-second pos. Pr: number
                    range_part = cs_part.split(".")[0].strip()  # first pos-second pos
                    start_pos = int(range_part.split("-")[0])  # first pos
                    signalp_data[protein_id] = start_pos
            else:
                signalp_data[protein_id] = None  # no signal peptide

    return signalp_data


def read_netsurfp(netsurp_file):
    """
    Reads NetSurfP prediction results and returns a dictionary of the
    predictions of each amino acids secondary structure and disorder
    for each protein.

    Parameters: netsurp_file: Path to the SignalP results file.

    Returns:
        dict with protein IDs as keys and a list of dictionaries per amino
        acid:
        {
            "pos": amino acid number,
            "aa": amino acid letter,
            "structure": H/S/C,
            "disorder": D/O
        }
    """
    linker_secondary_structure = {}
    amino_acid_predictions = []
    structure_prediction = None
    disorder_prediction = None
    previous_pid = None

    with open(netsurp_file, "r") as infile:
        for line in infile:
            parts = line.split(",")

            # skip header
            if parts[0].startswith("id"):
                continue

            pid = parts[0].strip(">")
            amino_acid = parts[1]
            amino_acid_pos = parts[2]

            helix_probability = float(parts[6])
            strand_probability = float(parts[7])
            coil_probability = float(parts[8])
            disorder_probability = float(parts[20])

            # determine structure
            if helix_probability > strand_probability and helix_probability > coil_probability:
                structure_prediction = "H"
            elif strand_probability > helix_probability and strand_probability > coil_probability:
                structure_prediction = "S"
            else:
                structure_prediction = "C"

            # determine disorder
            if disorder_probability > 0.5:
                disorder_prediction = "D"  # disordered
            else:
                disorder_prediction = "O"  # ordered

            # if new protein ID reset amino acid predictions
            if pid != previous_pid:
                amino_acid_predictions = []

            # store info for each amino acid
            amino_acid_predictions.append({
                "pos": amino_acid_pos,
                "aa": amino_acid,
                "structure": structure_prediction,
                "disorder": disorder_prediction
            })

            linker_secondary_structure[pid] = amino_acid_predictions

            previous_pid = pid  # to keep track of the pid

    return linker_secondary_structure
