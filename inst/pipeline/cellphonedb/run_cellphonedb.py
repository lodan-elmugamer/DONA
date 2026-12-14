# ============================================================
# Script: run_cellphonedb.py
#
# Purpose:
# Runs the CellPhoneDB statistical analysis for one condition.
# Called by run_cellphonedb.sh. It is a separate file (not code
# piped into Python) because CellPhoneDB starts several worker
# processes, and on macOS each worker has to re-read this file.
# ============================================================

import sys

from cellphonedb.src.core.methods import cpdb_statistical_analysis_method


def main():
    cpdb_file, input_folder, output_folder, threads, seed = sys.argv[1:6]
    cpdb_statistical_analysis_method.call(
        cpdb_file_path=cpdb_file,
        meta_file_path=input_folder + "/metadata.txt",
        counts_file_path=input_folder,
        counts_data="hgnc_symbol",
        output_path=output_folder,
        threads=int(threads),
        debug_seed=int(seed),
    )


if __name__ == "__main__":
    main()
