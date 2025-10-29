
import statistics
import re


def linker_statistics(linker_sequences):
    """
    Calculates basic statistics on linker sequence lengths.

    Parameters: dict of protein IDs to linker sequences.

    Returns: dict with statistics.
    """
    linker_lengths = {}

    for pid, sequence in linker_sequences.items():
        linker_length = len(sequence)
        linker_lengths[pid] = linker_length

    lengths = list(linker_lengths.values())

    # only calculate stats if there is 3 or more sequences
    if len(lengths) >= 2:
        return {
            "count": len(lengths),
            "min": min(lengths),
            "max": max(lengths),
            "range": max(lengths) - min(lengths),
            "mean": round(statistics.mean(lengths), 2),  # round to two decimals
            "median": statistics.median(lengths)
            }


def extract_cbm_tag(filename):
    """
    Extracts CBM type from a filename using regex.

    Parameters: filename containing CBM tag.

    Returns: Extracted CBM tag or None if not found.
    """
    cbm_pattern = re.compile(r"CBM[0-9][0-9]?")  # matches CBM 0-99
    cbm_match = cbm_pattern.search(filename)  # search for the cbm pattern in the fasta filename
    if cbm_match:  # if there is a cbm in the filename
        return cbm_match.group()  # return the string that was matched
    else:
        return None


def write_linker_stats(output_file, fasta_files):
    """
    Processes multiple fasta files and writes linker statistics to an output file.

    Parameters:
        output_file: Path to the output file.
        fasta_files: List of FASTA file paths.
    """
    from scripts.fasta_tools import read_fasta  # import from other script

    with open(output_file, "w") as outfile:
        outfile.write("CBM Type\tMean\tMedian\tMin\tMax\tRange\t# of Sequences\n")

        for fasta_file in fasta_files:
            linker_sequences = read_fasta(fasta_file)
            stats = linker_statistics(linker_sequences)
            cbm_tag = extract_cbm_tag(fasta_file)

            if stats and cbm_tag:
                outfile.write(
                    f"{cbm_tag}\t{stats['mean']}\t{stats['median']}\t{stats['min']}\t"
                    f"{stats['max']}\t{stats['range']}\t{stats['count']}\n"
                )


def subtract_linkers(full_proteins, linkers):
    non_linker_sequences = {}

    for accession, full_sequence in full_proteins.items():
        if accession in linkers:  # only include the proteins that have a linker sequence
            linker_sequence = linkers[accession]
            # remove the linker from the full protein sequence
            non_linker_sequence = full_sequence.replace(linker_sequence, "")  # replace the linker sequence with nothing
            non_linker_sequences[accession] = non_linker_sequence

    return non_linker_sequences


def aa_count(protein_sequences):

    counts = {
        "R": 0, "H": 0, "K": 0, "D": 0, "E": 0, "S": 0,
        "T": 0, "N": 0, "Q": 0, "C": 0, "W": 0, "G": 0,
        "P": 0, "A": 0, "V": 0, "I": 0, "L": 0, "M": 0,
        "F": 0, "Y": 0
    }

    for sequence in protein_sequences.values():
        for amino_acid in sequence:
            if amino_acid in counts:
                counts[amino_acid] += 1

    return counts
