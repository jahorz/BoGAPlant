#!/usr/bin/env python3
"""
optimize_filter.py v1.0

Find GeMoMa GAF filter thresholds by grid search.

GeMoMa writes four quality attributes for every predicted transcript in its GFF:
    score/aa : alignment score per amino acid (computed here from "score" and "aa")
    iAA      : identical amino acids, fraction relative to the reference protein
    pAA      : positive amino acids, fraction relative to the reference protein
    lpm      : longest partial match, in percent

The script tests every combination of minimum thresholds for these four attributes.
For each combination it counts which transcripts, genes and complete BUSCOs would be
lost if the filter were applied. Combinations that lose more than --max_busco_loss
percent of complete BUSCOs are discarded. Of the remaining combinations, the one that
removes the most genes (i.e. keeps the fewest) is selected; ties are broken by the
lower BUSCO loss.

Input:
    --gff    unfiltered GeMoMa GFF (with score, aa, iAA, pAA, lpm on mRNA lines)
    --busco  BUSCO full_table.tsv from a protein-mode run on the same predictions

Output:
    stdout   the four selected thresholds "score/aa iAA pAA lpm",
             or "null" if no combination stayed within --max_busco_loss
    --log    a summary log of the search ranges and the selected combination
"""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import product
import numpy as np


# ---------------------------------------------------------------------------
# Input parsing
# ---------------------------------------------------------------------------

def parse_gff(gff_file):
    """
    Read transcript-to-gene links and filter attributes from a GeMoMa GFF.

    Returns
        mrna_to_gene : transcript -> gene
        values       : transcript -> parameter value
    """

    # transcript ID -> gene ID (from the Parent attribute)
    mrna_to_gene = {}
    # transcript ID -> {"score_per_aa", "iAA", "pAA", "lpm"}
    values = {}

    with open(gff_file) as f:

        for line in f:

            # Skip header and comment lines (##gff-version, ##sequence-region, ...)
            if line.startswith("#"):
                continue

            cols = line.rstrip().split("\t")

            # Ignore anything that is not a regular 9-column feature line,
            # e.g. the sequence part after ##FASTA
            if len(cols) != 9:
                continue

            feature = cols[2]

            # Only transcript lines carry the GeMoMa quality attributes
            if feature not in ("mRNA","transcript"):
                continue

            # Column 9 holds "key=value;key=value;..." -> dictionary.
            # split("=", 1) keeps "=" inside values intact.
            attrs = dict(
                x.split("=",1)
                for x in cols[8].split(";")
                if "=" in x
            )

            tid = attrs.get("ID")
            gid = attrs.get("Parent")

            # Record which gene each transcript belongs to
            if tid and gid:
                mrna_to_gene[tid] = gid

            try:

                # score/aa normalizes the alignment score by protein length
                score = float(attrs["score"])
                aa = float(attrs["aa"])

                values[tid] = {
                    "score_per_aa": score / aa,
                    "iAA": float(attrs["iAA"]),
                    "pAA": float(attrs["pAA"]),
                    "lpm": float(attrs["lpm"])
                }

            # Transcripts with a missing or non-numeric attribute, or aa = 0,
            # are left out of `values`. They can therefore never be filtered out,
            # and a gene containing such a transcript can never be removed.
            except (KeyError, ValueError, ZeroDivisionError):
                pass

    return mrna_to_gene, values


def parse_busco(busco_file):
    """
    Return BUSCO -> transcript IDs mapping.

    Only rows with status "Complete" (single-copy complete) are used.
    "Duplicated", "Fragmented" and "Missing" rows are ignored, so the BUSCO
    loss computed later refers to single-copy complete BUSCOs only.

    The sequence IDs in column 3 are expected to match the transcript IDs in
    the GFF (the predicted proteins are named after their transcripts).
    """
    # BUSCO ID -> set of transcript IDs that were found as complete hits
    busco_hits = defaultdict(set)

    with open(busco_file) as f:
        for line in f:
            # Skip the BUSCO header lines
            if line.startswith("#"):
                continue

            cols = line.rstrip().split("\t")
            # Missing BUSCOs have only two columns (no sequence)
            if len(cols) < 3:
                continue

            busco = cols[0]
            status = cols[1]
            seqid = cols[2]

            if status != "Complete":
                continue

            busco_hits[busco].add(seqid)
        
    return busco_hits


# ---------------------------------------------------------------------------
# Grid evaluation
# ---------------------------------------------------------------------------

def evaluate_spa(args_tuple):
    """
    Evaluate all iAA x pAA x lpm combinations for one fixed score/aa threshold.

    One call of this function is one parallel job. Everything is passed as a
    single tuple because ProcessPoolExecutor.submit hands over one argument.

    Returns a list with one result dictionary per combination that stays
    within max_busco_loss; combinations above it are dropped.
    """

    spa, iaa_values, paa_values, lpm_values, values, gene_to_tx, busco_hits, total_transcripts, total_genes, total_buscos, max_busco_loss = args_tuple

    best = None  # not used in this function
    results = []

    # All combinations of the remaining three thresholds
    for iaa, paa, lpm in product(
        iaa_values,
        paa_values,
        lpm_values
    ):

        # A transcript is removed if it fails at least one threshold.
        # The comparisons are "<", so a value equal to the threshold is kept.
        removed_tx = {
            tx
            for tx, p in values.items()
            if (
                p["score_per_aa"] <= spa
                or
                p["iAA"] < iaa
                or
                p["pAA"] < paa
                or
                p["lpm"] < lpm
            )
        }

        # A gene is removed only if all of its transcripts are removed
        removed_genes = {
            gene
            for gene, txs in gene_to_tx.items()
            if txs.issubset(removed_tx)
        }

        # A BUSCO is lost only if all transcripts that hit it are removed
        lost_buscos = sum(
            1
            for hits in busco_hits.values()
            if hits.issubset(removed_tx)
        )

        # Raises ZeroDivisionError if the table has no complete BUSCOs
        busco_loss_pct = 100 * lost_buscos / total_buscos

        # Discard combinations that lose too many BUSCOs
        if busco_loss_pct > max_busco_loss:
            continue

        result = {
            "spa": spa,
            "iaa": iaa,
            "paa": paa,
            "lpm": lpm,
            "busco_loss_pct": busco_loss_pct,
            "removed_tx": len(removed_tx),
            "removed_genes": len(removed_genes),
            "removed_tx_pct": 100 * len(removed_tx) / total_transcripts,
            "removed_gene_pct": 100 * len(removed_genes) / total_genes
        }

        results.append(result)

    return results


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():

    # ----- Command-line arguments ------------------------------------------

    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", required=True)
    ap.add_argument("--busco", required=True, help="BUSCO full_table.tsv")

    # Search range for each threshold: start, stop (inclusive) and step
    ap.add_argument("--spa_start",type=float,required=False,default=0.2) 
    ap.add_argument("--spa_stop",type=float,required=False,default=5)
    ap.add_argument("--spa_step",type=float,required=False,default=0.2)

    ap.add_argument("--iaa_start",type=float,required=False,default=0.1)
    ap.add_argument("--iaa_stop",type=float,required=False,default=0.9)
    ap.add_argument("--iaa_step",type=float,required=False,default=0.05)

    ap.add_argument("--paa_start",type=float,required=False,default=0.1)
    ap.add_argument("--paa_stop",type=float,required=False,default=0.9)
    ap.add_argument("--paa_step",type=float,required=False,default=0.05)

    ap.add_argument("--lpm_start",type=float,required=False,default=0)
    ap.add_argument("--lpm_stop",type=float,required=False,default=100)
    ap.add_argument("--lpm_step",type=float,required=False,default=5)

    ap.add_argument("--max_busco_loss", type=float, required=False,default=0.5,help="Maximum allowed BUSCO loss in percent")
    ap.add_argument("--log", default="threshold_optimization.log", help="Summary log file for documentation")
    ap.add_argument("--verbose", action="store_true", required=False)

    args = ap.parse_args()

    # ----- Read inputs -----------------------------------------------------

    if args.verbose:
        print("Parsing GFF...")

    mrna_to_gene, values = parse_gff(
        args.gff        
    )

    if args.verbose:
        print("Parsing BUSCO table...")

    busco_hits = parse_busco(args.busco)

    # Totals used as denominators for the percentages
    total_buscos = len(busco_hits)                    # complete (single-copy) BUSCOs
    total_transcripts = len(values)                   # transcripts with all attributes
    total_genes = len(set(mrna_to_gene.values()))     # all genes with a transcript

    # Invert transcript -> gene into gene -> set of transcripts
    gene_to_tx = defaultdict(set)

    for tx, gene in mrna_to_gene.items():
        gene_to_tx[gene].add(tx)

    # ----- Build the search grid -------------------------------------------

    best = None

    # Number of steps per threshold, for the verbose output and the log.
    # Note: int() truncates, so float rounding can make these counts one
    # lower than the number of values np.arange actually produces below.
    spa_count = int(((args.spa_stop - args.spa_start)/args.spa_step) + 1)
    iaa_count = int(((args.iaa_stop - args.iaa_start)/args.iaa_step) + 1)
    paa_count = int(((args.paa_stop - args.paa_start)/args.paa_step) + 1)
    lpm_count = int(((args.lpm_stop - args.lpm_start)/args.lpm_step) + 1)
    combinations = spa_count * iaa_count * paa_count * lpm_count

    if args.verbose:
        print(f"testing {spa_count} score/aa steps")
        print(f"testing {iaa_count} iaa steps")
        print(f"testing {paa_count} paa steps")
        print(f"testing {lpm_count} lpm steps")
        print(f"total combinations to be tested: {combinations}")
    
    # Threshold values for each attribute. Adding step/2 to the stop value
    # makes the range include the stop value despite float rounding.
    spa_values = np.arange(
        args.spa_start,
        args.spa_stop + args.spa_step/2,
        args.spa_step
    )

    iaa_values = np.arange(
        args.iaa_start,
        args.iaa_stop + args.iaa_step/2,
        args.iaa_step
    )

    paa_values = np.arange(
        args.paa_start,
        args.paa_stop + args.paa_step/2,
        args.paa_step
    )

    lpm_values = np.arange(
        args.lpm_start,
        args.lpm_stop + args.lpm_step/2,
        args.lpm_step
    )

    # ----- Run the grid search in parallel ---------------------------------

    # One job per score/aa value; each job tests all iAA x pAA x lpm values
    jobs = []

    for spa in spa_values:

        if args.verbose:
            print(f"appending job for score/aa: {round(spa, 2)} ")

        jobs.append(
            (
                spa,
                iaa_values,
                paa_values,
                lpm_values,
                values,
                gene_to_tx,
                busco_hits,
                total_transcripts,
                total_genes,
                total_buscos,
                args.max_busco_loss
            )
        )

    # Collects every combination that stayed within max_busco_loss
    all_results = []

    # Uses one worker process per CPU core by default
    with ProcessPoolExecutor() as executor:

        if args.verbose:
            print("Processing...")

        futures = [
            executor.submit(evaluate_spa, job)
            for job in jobs
        ]

        # Results are added in the order the jobs finish, not the grid order
        for future in as_completed(futures):

            all_results.extend(
                future.result()
            )

    # ----- Select the best combination -------------------------------------

    # Best = most genes removed; on a tie, the lower BUSCO loss wins.
    # A remaining tie goes to the first such result in all_results, which
    # depends on job completion order (see as_completed above).

    # No combination kept the BUSCO loss within max_busco_loss:
    # report null instead of failing on max() of an empty list
    if all_results:
        best = max(
            all_results,
            key=lambda x: (
                x["removed_genes"],
                -x["busco_loss_pct"]
            )
        )
    else:
        best = None

    # ----- Write the summary log -------------------------------------------

    with open(args.log, "w") as log:

        log.write("GeMoMa threshold optimization\n")
        log.write("============================\n\n")

        # Input files
        log.write(f"GFF: {args.gff}\n")
        log.write(f"BUSCO table: {args.busco}\n\n")

        # Search ranges as given on the command line
        log.write("Search ranges\n")
        log.write("-------------\n")
        log.write(
            f"score/aa : {args.spa_start} - {args.spa_stop} "
            f"(step {args.spa_step})\n"
        )
        log.write(
            f"iAA      : {args.iaa_start} - {args.iaa_stop} "
            f"(step {args.iaa_step})\n"
        )
        log.write(
            f"pAA      : {args.paa_start} - {args.paa_stop} "
            f"(step {args.paa_step})\n"
        )
        log.write(
            f"lpm      : {args.lpm_start} - {args.lpm_stop} "
            f"(step {args.lpm_step})\n\n"
        )

        log.write(f"Maximum BUSCO loss: {args.max_busco_loss}%\n")
        # Count from the step calculation above (may be slightly too low)
        log.write(f"Tested combinations: {combinations}\n\n")

        log.write("Best parameter set\n")
        log.write("------------------\n")

        if best is None:
            # No combination passed: document this instead of failing
            log.write(
                "null: no parameter combination kept the BUSCO loss "
                f"within {args.max_busco_loss}%\n"
            )
        else:
            # Selected thresholds
            log.write(f"score/aa : {best['spa']:.2f}\n")
            log.write(f"iAA      : {best['iaa']:.2f}\n")
            log.write(f"pAA      : {best['paa']:.2f}\n")
            log.write(f"lpm      : {best['lpm']:.2f}\n\n")

            # Effect of the selected thresholds on BUSCOs, transcripts and genes
            log.write(f"BUSCO loss          : {best['busco_loss_pct']:.3f}%\n")
        
            log.write(
                f"Removed transcripts : {best['removed_tx']} "
                f"({best['removed_tx_pct']:.2f}%)\n"
            )
            kept_tx = total_transcripts - best["removed_tx"]
            log.write(
                f"Kept transcripts    : {kept_tx} "
                f"({100*kept_tx/total_transcripts:.2f}%)\n"
            )
            log.write(
                f"Removed genes       : {best['removed_genes']} "
                f"({best['removed_gene_pct']:.2f}%)\n"
            )
        
            kept_genes = total_genes - best["removed_genes"]

            log.write(
                f"Kept genes          : {kept_genes} "
                f"({100*kept_genes/total_genes:.2f}%)\n"
            )

    # ----- Report the result on stdout -------------------------------------

    # The calling wrapper reads this line: either "null" or the four
    # thresholds "score/aa iAA pAA lpm", rounded to two decimals
    if best is None:
        print("null")
    else:
        print(round(best['spa'],2),round(best['iaa'],2),round(best['paa'],2),round(best['lpm'],2))

    if args.verbose:
        print(f"\nDetailed results written to: {args.log}")


if __name__ == "__main__":
    main()
