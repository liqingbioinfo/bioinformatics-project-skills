import pandas as pd
import numpy as np
import sys
import bisect
from collections import defaultdict

def merge_intervals(intervals):
    """
    Given a list of (start, end) intervals sorted by start,
    merges overlapping intervals and returns a new list of (start, end).
    """
    merged = []
    current_start, current_end = intervals[0]
    for i in range(1, len(intervals)):
        start, end = intervals[i]
        if start <= current_end:
            # Overlaps with the current interval, so merge
            current_end = max(current_end, end)
        else:
            # No overlap, push the current interval and reset
            merged.append((current_start, current_end))
            current_start, current_end = start, end
    # Append the last interval
    merged.append((current_start, current_end))
    return merged

def read_bed_to_interval_dict(bed_file):
    """
    Reads a single BED file and returns a dict:
      dict[chrom] = list of (start, end) intervals (merged, non-overlapping).
    Here, chrom is stored as an integer (1..22) for 'chr1'..'chr22' lines.
    Lines not matching these chromosomes are skipped.
    """
    intervals_by_chrom = defaultdict(list)
    with open(bed_file, 'r') as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.strip().split()
            # The chromosome in the BED file
            chrom_str = parts[0]
            # Check if chromosome is one of chr1..chr22
            if chrom_str in [
                "chr1","chr2","chr3","chr4","chr5","chr6",
                "chr7","chr8","chr9","chr10","chr11","chr12",
                "chr13","chr14","chr15","chr16","chr17","chr18",
                "chr19","chr20","chr21","chr22"
            ]:
                # Convert 'chrX' -> integer X
                chrom = int(chrom_str.replace("chr", ""))
                start = int(parts[1])
                end   = int(parts[2])
                # Collect intervals per chromosome
                intervals_by_chrom[chrom].append((start, end))
    # Merge intervals for each chromosome
    interval_dict = {}
    for chrom, intervals in intervals_by_chrom.items():
        intervals.sort(key=lambda x: x[0])  # Sort by start position
        merged = merge_intervals(intervals) # Assume merge_intervals is defined
        interval_dict[chrom] = merged
    return interval_dict


def snp_in_intervals(chrom, pos, interval_list):
    """
    Binary search to check if (pos) is within any interval in interval_list.
    interval_list is a sorted list of (start, end).
    Returns True/False.
    """
    # If chromosome has no intervals, quickly return False
    if not interval_list:
        return False
    left, right = 0, len(interval_list) - 1
    while left <= right:
        mid = (left + right) // 2
        start, end = interval_list[mid]
        if start <= pos <= end:
            return True
        elif pos < start:
            right = mid - 1
        else:
            left = mid + 1
    return False
    
# 2. Build tfs intervals
def build_tf_interval_dicts(tf_bed_files):
    """
    For each TF, read its BED file and store the merged intervals in a dict.
    Returns a dictionary:
       tf_interval_dict[TF_name][chrom] = list of (start, end)
    """
    tf_interval_dict = {}
    for tf_name, bed_file in tf_bed_files.items():
        tf_interval_dict[tf_name] = read_bed_to_interval_dict(bed_file)
    return tf_interval_dict
    
# 3. Generate occupancy matrix
def generate_tf_occupancy_matrix(snp_file, tf_interval_dict, output_file, output_LE1):
    """
    Reads a SNP file line-by-line:
        - Each line has: CHR, POS38, POS, SNP, A1, A2, ...
        - For each SNP, checks if it's in each TF's intervals.
        Writes a row of 0/1 for each TF to 'output_file'.
    """
    # Get a consistent list of TF names and sort them (optional, but good for consistent column ordering)
    tf_names = sorted(tf_interval_dict.keys())
    n_tfs = len(tf_names)
    with open(snp_file, 'r') as snp_f, open(output_file, 'w') as out_f, open(output_file+".log", 'w') as log_f:      
        # Read and discard the first line from snp_f (it's presumably a header)
        header_line = snp_f.readline()       
        # Write a new header to the output
        # e.g., "CHR POS38 POS SNP A1 A2 TF1 TF2 ... TFN"
        header = ["CHR","POS38","POS","SNP","A1","A2"] + tf_names
        out_f.write("\t".join(header) + "\n")
        for line in snp_f:
            line = line.strip()
            if not line:
                continue            
            parts = line.split()
            # parts[0] = CHR, parts[1] = POS38, parts[2] = POS, parts[3] = SNP, parts[4] = A1, parts[5] = A2, etc.
            chrom = int(parts[0])  # e.g. "chr1", or "1", depending on your file
            pos_str = parts[1]  # POS38
            # We'll fill row_occupancy with "0" or "1" for each TF
            row_occupancy = []
            # Try converting pos_str to int. If it fails (missing/NA/non-numeric), fill with 0s.
            try:
                pos = int(float(pos_str))  # Convert safely (some data might be float-like)                
                # For each TF, check membership in intervals
                for tf_name in tf_names:
                    interval_dict_for_tf = tf_interval_dict[tf_name]
                    if chrom in interval_dict_for_tf:
                        # snp_in_intervals is assumed to do a binary search
                        in_region = snp_in_intervals(chrom, pos, interval_dict_for_tf[chrom])
                        row_occupancy.append(1 if in_region else 0)
                    else:
                        # No intervals for this chromosome, so definitely 0
                        row_occupancy.append(0)
            except ValueError:
                # If we can't parse the position (NA or non-numeric),
                # fill row with zeros for all TFs
                row_occupancy = [0] * n_tfs
            log_f.write(line+"\n")
            log_f.write(",".join([str(x) for x in row_occupancy])+"\n")
            # Construct the output row (original 6 columns + occupancy columns)
            # If your file has more columns beyond columns[5], adjust accordingly.
            if output_LE1:
                if(sum(row_occupancy)>0):
                    print(line+" occupied by TFs")
                    row_output = parts[:6] + [str(occup) for occup in row_occupancy]
                    out_f.write("\t".join(row_output) + "\n")
                #else:
                    #print(line)
            else:
                row_output = parts[:6] + [str(occup) for occup in row_occupancy]
                out_f.write("\t".join(row_output) + "\n")