#!/usr/bin/python

####################################################################################################
##### Jose Barba-Montoya ###########################################################################
##### MSA Conctatenation ###########################################################################
####################################################################################################

import os

from pathlib import Path

##### Specify the directory containing the matrix files
input_directory = Path(__file__).resolve().parent

##### Set the working directory to a specific path
#os.chdir('/u/erdos/jbarba/concat_fasta')

##### Specify the directory containing the matrix files
#input_directory = "/u/erdos/jbarba/concat_fasta"

def read_fasta(file_path):
    sequences = {}
    current_sequence = None

    with open(file_path, 'r') as file:
        for line in file:
            line = line.strip()
            if line.startswith('>'):
                current_sequence = line[1:]
                sequences[current_sequence] = []
            else:
                sequences[current_sequence].append(line)

    return sequences

def get_unique_sequence_names(msas):
    unique_sequence_names = set()
    
    for msa in msas:
        unique_sequence_names.update(msa.keys())
    
    return list(unique_sequence_names)

def expand_alignment(msa, unique_sequence_names):
    expanded_msa = {}
    
    for sequence_name in unique_sequence_names:
        if sequence_name in msa:
            expanded_msa[sequence_name] = msa[sequence_name]
        else:
            # If the sequence is missing in the current MSA, add gaps of the same length as the longest sequence
            longest_sequence = max(msa.values(), key=lambda x: len("".join(x)))
            gap_sequence = '-' * len("".join(longest_sequence))
            expanded_msa[sequence_name] = [gap_sequence]
    
    return expanded_msa

def concatenate_msas(msas):
    unique_sequence_names = get_unique_sequence_names(msas)
    
    # Create a dictionary to store concatenated sequences
    concat_msa = expand_alignment(msas[0], unique_sequence_names)  # Initialize with the first MSA
    
    # Iterate through each MSA and add sequence data or gaps
    for msa in msas[1:]:
        expanded_msa = expand_alignment(msa, unique_sequence_names)
        for sequence_name, sequence_data in expanded_msa.items():
            concat_msa[sequence_name].extend(sequence_data)
    
    return concat_msa

def write_concatenated_msa(concat_msa, output_file):
    with open(output_file, 'w') as file:
        for sequence, sequence_data in concat_msa.items():
            file.write(f'>{sequence}\n')
            file.write(''.join(sequence_data) + '\n')

def check_alignment_lengths(msas, input_files):
    # Initialize a dictionary to store the lengths of sequences in each alignment
    alignment_lengths = {}

    for input_file, msa in zip(input_files, msas):
        shorter_sequences = []  # List to store the names of shorter sequences
        lengths = set()
        for sequence, sequence_data in msa.items():
            seq_length = len("".join(sequence_data))
            lengths.add(seq_length)

        # Check if all sequences in the alignment have the same length
        if len(lengths) == 1:
            alignment_lengths[input_file] = list(lengths)[0]
        else:
            print(f"Warning: In Alignment {input_file}, sequences have different lengths.")
            # Identify and store the names of shorter sequences
            min_length = min(lengths)
            for sequence, sequence_data in msa.items():
                if len("".join(sequence_data)) == min_length:
                    shorter_sequences.append(sequence)

            # Print the names of shorter sequences
            print(f"Shorter sequences in Alignment {input_file}: {', '.join(shorter_sequences)}")

    return alignment_lengths

if __name__ == '__main__':
    input_files = [file for file in os.listdir(input_directory) if file.endswith(".fasta")]
    output_file = "concatenation_alignment.fas"

    msas = []
    for input_file in input_files:
        msa = read_fasta(os.path.join(input_directory, input_file))  # Provide the full path to the input file
        msas.append(msa)

    # Check alignment lengths and identify shorter sequences
    alignment_lengths = check_alignment_lengths(msas, input_files)
    for alignment, length in alignment_lengths.items():
        print(f"{alignment}: All sequences have length {length}")

    concat_msa = concatenate_msas(msas)
    write_concatenated_msa(concat_msa, output_file)
