"""Extract Table S4 node ages and optionally calculate ESS from a BEAST trace."""
import argparse
import csv
import gzip
from pathlib import Path

import numpy as np

from mito_utils import DATA, OUT, INGROUP, OUTGROUP3, label
from phylo_trees import beast_node_ages, read_annotated_tree

FOCAL = ("ZPPL-1", "NC_060625.1", "KT601071.1")
EASTERN = FOCAL + ("OR522721.1", "PZ130025.1", "NC_081000.1", "PX652175.1")
BOULENOPHRYS = [acc for acc in INGROUP if acc not in ("PZ542250.1", "MZ364157.1", "NC_018785.1", "PZ240004.1")]
GROUPS = [
    ("C1", "Pelobatidae vs Megophryidae (root)", "N(112, 8.24)", ["ZPPL-1"] + INGROUP + OUTGROUP3),
    ("C2", "Crown Megophryidae", "N(68, 5.31)", ["ZPPL-1"] + INGROUP + OUTGROUP3[1:]),
    ("", "Crown Leptobrachiinae", "", OUTGROUP3[1:]),
    ("", "Crown Megophryinae", "", ["ZPPL-1"] + INGROUP),
    ("", "MRCA of the B. jinggangensis lineage and M. gigantica", "", ["ZPPL-1"] + [acc for acc in INGROUP if acc != "PZ542250.1"]),
    ("", "MRCA of the B. jinggangensis lineage and M. maosonensis", "", ["ZPPL-1", "PZ240004.1"] + BOULENOPHRYS),
    ("", "MRCA of the B. jinggangensis lineage and M. omeimontis", "", ["ZPPL-1"] + BOULENOPHRYS),
    ("", "M. gigantica + M. shapingensis", "", ("MZ364157.1", "NC_018785.1")),
    ("", "M. omeimontis + (B. sangzhiensis + B. spinata)", "", ("KP728257.1", "OQ830572.1", "ON646614.1")),
    ("", "B. boettgeri + P. tuberogranulata", "", ("OR529440.1", "OQ830573.1")),
    ("", "Eastern Boulenophrys group", "", EASTERN),
    ("", "B. sanmingensis + B. baishanzuensis", "", ("PZ130025.1", "NC_081000.1")),
    ("", "B. jinggangensis lineage + B. xianjuensis", "", FOCAL + ("PX652175.1",)),
    ("", "Three mitogenomes of the B. jinggangensis lineage", "", FOCAL),
    ("", "B. jinggangensis + M. sp. FH-2015", "", ("ZPPL-1", "KT601071.1")),
]


def write_node_ages(tree_path, output):
    tree = read_annotated_tree(tree_path)
    nodes = {frozenset(tip.name for tip in node.get_terminals()): node for node in tree.get_nonterminals()}
    rows = []
    for calibration, description, prior, accessions in GROUPS:
        tips = frozenset(map(label, accessions))
        node = nodes.get(tips)
        if node is None:
            # A new run can return a different MCC topology.
            rows.append((calibration, description, prior, "", "", "", "", "|".join(accessions)))
            continue
        median, low, high, posterior = beast_node_ages(node)
        rows.append((calibration, description, prior, f"{median:.4f}", f"{low:.4f}", f"{high:.4f}", f"{posterior:.5f}", "|".join(accessions)))

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        csv_writer = csv.writer(handle)
        csv_writer.writerow(("Calibration", "Node", "Prior_Ma", "Median_Ma", "HPD95_low_Ma", "HPD95_high_Ma", "Posterior", "Tip_accessions"))
        csv_writer.writerows(rows)
    print(f"Saved {output}")


def effective_sample_size(values):
    # Initial positive sequence of paired autocovariances, following Tracer.
    n = len(values)
    if n < 3 or np.all(values == values[0]):
        return float("nan")
    centered = values - values.mean()
    spectrum = np.fft.rfft(centered, 2 * n)
    covariance = np.fft.irfft(spectrum * spectrum.conjugate())[:n] / (n - np.arange(n))
    integral = covariance[0]
    for lag in range(2, min(n, 2000), 2):
        pair = covariance[lag - 1] + covariance[lag]
        if pair <= 0:
            break
        integral += 2 * pair
    return n * covariance[0] / integral


def write_ess(log_path, output, burn_in):
    open_log = gzip.open if log_path.suffix == ".gz" else open
    with open_log(log_path, "rt", encoding="utf-8") as log:
        rows = (line for line in log if line.strip() and not line.lstrip().startswith("#"))
        names = next(rows).split()
        samples = np.loadtxt(rows, ndmin=2)
    if samples.shape[1] != len(names) or len(samples) < 3 or not np.all(np.diff(samples[:, 0]) > 0):
        raise ValueError(f"Expected one trace with consecutive unique samples in {log_path}")

    start = int(len(samples) * burn_in / 100)
    after_burn_in = samples[start:]
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("Parameter", "ESS", "Burn_in_percent", "Retained_samples", "First_generation", "Last_generation"))
        for index, name in enumerate(names[1:], start=1):
            ess = effective_sample_size(after_burn_in[:, index])
            writer.writerow((name, f"{ess:.2f}", burn_in, len(after_burn_in), int(after_burn_in[0, 0]), int(after_burn_in[-1, 0])))
    print(f"Saved {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tree", type=Path, default=DATA / "trees/BEAST_MCC_chain_result.tree")
    parser.add_argument("--log", type=Path, help="BEAST parameter log (.log or .log.gz)")
    parser.add_argument("--output-dir", type=Path, default=OUT)
    parser.add_argument("--burn-in", type=int, default=10, help="discard this first percentage of trace samples")
    args = parser.parse_args()
    if not 0 <= args.burn_in < 100:
        parser.error("--burn-in must be from 0 to 99")
    write_node_ages(args.tree, args.output_dir / "TableS4_BEAST_node_ages.csv")
    if args.log:
        write_ess(args.log, args.output_dir / "BEAST_ESS.csv", args.burn_in)


if __name__ == "__main__":
    main()
