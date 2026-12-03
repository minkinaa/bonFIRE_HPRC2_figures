#!/usr/bin/env python3

#This script was generated with the assistance of Microsoft Copilot.
#
#Please enter the path to your search directory into this script.
#
#The input .csv file is prompted for, and requires the following columns:
#   1. Name of input fasta file
#   2. Contig id
#   3. start coordinate
#   4. End coordinate
#
#The script also prompts you to add, if desired, any additional "cushion" sequence
#(symmetrically, e.g. 100 = 100 bp on either side of the coordinates given).
#
#The script creates a joint fasta with sequence from every assembly in the directory.



import gzip
import os
import csv

# Input files
input_csv = input("Enter the path to the CSV file of coordinates: ")
output_fasta = input("Enter the name & path of the output fasta: ")
cushion = input("Enter the distance (e.g. 10000) on either side of the aligned sequence to include: ")
search_dir = "path/to/assemblies"


#input file clear
def open_fasta(path):
    """
    Open FASTA files that may or may not be gzipped,
    regardless of file extension.
    """
    with open(path, "rb") as fh:
        magic = fh.read(2)

    # gzip magic number
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    else:
        return open(path, "r")

# Create or clear the output FASTA file
with open(output_fasta, "w") as out_f:
    # Process each line in the CSV file
    with open(input_csv, "r") as csvfile:
        reader = csv.reader(csvfile)
        for row in reader:
            if len(row) < 4:
                continue  # Skip malformed lines

            fasta_file, read_id, start_str, end_str = row[:4]
            try:
                start = int(start_str)
                end = int(end_str)
                cushion = int(cushion)
            except ValueError:
                continue  # Skip lines with invalid coordinates
            full_path = os.path.join(search_dir, fasta_file)

            # Check if the FASTA file exists
            if not os.path.exists(full_path):
                print(f"File not found: {full_path}")
                continue

# Search for the read ID in the FASTA file
            found = False
            with open_fasta(full_path) as handle:
                write_flag = False
                header = ""
                sequence_lines = []

                for fasta_line in handle:
                    fasta_line = fasta_line.strip()
                    if fasta_line.startswith(">"):
                        if write_flag:
                            full_sequence = "".join(sequence_lines)
                            extracted_sequence = full_sequence[max(0, start - cushion): end + cushion]
                            with open(output_fasta, "a") as out_f:
#                                header = header.replace("#", "_")
                                out_f.write(f"{header}\t{start}\t{end}\t{cushion}\n")
                                out_f.write(extracted_sequence + "\n")
                                found = True
                                break  # Found and wrote the sequence, move to next TSV line

                        # Start a new sequence
                        header = fasta_line
                        sequence_lines = []
                        write_flag = fasta_line[1:].split()[0] == read_id
                    else:
                        if write_flag:
                            sequence_lines.append(fasta_line)
            # Debugging
            if found:
                print(f"Found and wrote read ID: {read_id}")
            else:
                print(f"Read ID not found: {read_id}")

print(f"Sequences have been extracted and saved to {output_fasta}.")
