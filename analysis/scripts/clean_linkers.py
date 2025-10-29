
def remove_xs(linker_sequences):
    cleaned_linker_sequences = {}

    for pid, sequence in linker_sequences.items():
        if "X" in sequence:
            continue
        else:
            cleaned_linker_sequences[pid] = sequence

    print("Original amount of linkers:", len(linker_sequences), "Linkers with no X in them:", len(cleaned_linker_sequences))
    return cleaned_linker_sequences
