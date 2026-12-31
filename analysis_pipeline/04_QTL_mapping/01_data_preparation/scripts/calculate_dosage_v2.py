#!/usr/bin/env python3
import sys
import gzip
import os

def open_maybe_gzip(filename, mode="rt"):
    if filename.endswith(".gz"):
        return gzip.open(filename, mode)
    else:
        return open(filename, mode)

def process_mc_value(mc_value):
    if not mc_value or mc_value == ".":
        return "."

    values = [v for v in mc_value.split(",") if v]  
    parsed = []

    for v in values:
        if "_" in v:
            parts = v.split("_")
            try:
                total = sum(int(x) for x in parts)
                parsed.append(total)
            except ValueError:
                continue
        else:
            try:
                parsed.append(int(v))
            except ValueError:
                continue

    if len(parsed) == 0:
        return "."
    else:
        avg = sum(parsed) / len(parsed)
        return str(avg)

def process_vcf(input_vcf, output_vcf):
    with open_maybe_gzip(input_vcf, "rt") as f_in:
        if output_vcf.endswith(".gz"):
            f_out = gzip.open(output_vcf, "wt")
        else:
            f_out = open(output_vcf, "w")

        with f_out:
            for line in f_in:
                if line.startswith("##"):
                    f_out.write(line)
                    continue

                if line.startswith("#CHROM"):
                    f_out.write('##FORMAT=<ID=MC_AVG,Number=1,Type=Float,Description="Average motif repeat count derived from MC field">\n')
                    f_out.write(line)
                    continue

                cols = line.strip().split("\t")
                format_col = cols[8]

                if "MC" not in format_col:
                    f_out.write(line)
                    continue

                format_fields = format_col.split(":")
                mc_index = format_fields.index("MC")

                new_format_col = format_col + ":MC_AVG"
                new_cols = cols[:8] + [new_format_col]

                for i in range(9, len(cols)):
                    sample_data = cols[i].split(":")
                    if len(sample_data) <= mc_index:
                        mc_avg = "."
                    else:
                        mc_value = sample_data[mc_index]
                        mc_avg = process_mc_value(mc_value)

                    sample_data_extended = sample_data + [mc_avg]
                    new_cols.append(":".join(sample_data_extended))

                f_out.write("\t".join(new_cols) + "\n")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python calculate_dosage_v2.py <input.vcf[.gz]> <output.vcf[.gz]>")
        sys.exit(1)

    input_vcf = sys.argv[1]
    output_vcf = sys.argv[2]

    if not os.path.exists(input_vcf):
        sys.exit(f"ERROR: input file not found: {input_vcf}")

    process_vcf(input_vcf, output_vcf)
    print(f" Done! Processed file saved to: {output_vcf}")
