"""Read annotated NEXUS trees and map Bayesian support to IQ-TREE splits."""
import argparse
import re
from io import StringIO
from pathlib import Path

from Bio import Phylo

OUTGROUP = "Pelobates_cultripes_NC_008144"


def read_annotated_tree(path):
    text = Path(path).read_text(encoding="utf-8")
    record = re.search(r"^\s*tree\s+\S+\s*=\s*([^;]+);", text, re.MULTILINE | re.IGNORECASE)
    if not record:
        raise ValueError(f"No NEXUS tree in {path}")
    translate = re.search(r"\btranslate\s+([^;]+);", text, re.IGNORECASE)
    names = {}
    if translate:
        for entry in translate.group(1).split(","):
            parts = entry.strip().split(maxsplit=1)
            if parts:
                names[parts[0]] = parts[1].strip("'")
    tree_string = record.group(1).strip()
    # MrBayes can put comments both before and after the branch length.
    # Retain the node posterior where Bio.Phylo can read it without ambiguity.
    if re.search(r"\[&prob=", tree_string):
        tree_string = re.sub(r"\)\[&prob=([0-9.eE+-]+)[^\]]*\]", r")\1", tree_string)
        tree_string = re.sub(r"\[[^\]]*\]", "", tree_string)

    tree = Phylo.read(StringIO(tree_string + ";"), "newick")
    for tip in tree.get_terminals():
        tip.name = names.get(tip.name, tip.name)
    return tree


def canonical_splits(tree):
    tips = frozenset(tip.name for tip in tree.get_terminals())
    if OUTGROUP not in tips:
        raise ValueError(f"Tree is missing the outgroup {OUTGROUP}")
    splits = {}
    for node in tree.get_nonterminals():
        side = frozenset(tip.name for tip in node.get_terminals())
        if 1 < len(side) < len(tips) - 1:
            splits[side if OUTGROUP not in side else tips - side] = node
    return tips, splits


def beast_node_ages(node):
    metadata = dict(re.findall(r"([\w%.]+)=(\{[^}]*\}|[^,]+)", node.comment or ""))
    try:
        median = float(metadata["height_median"])
        low, high = map(float, metadata["height_95%_HPD"][1:-1].split(","))
        posterior = float(metadata["posterior"])
    except (KeyError, ValueError) as error:
        raise ValueError("Expected an MCC node with median height, 95% HPD and posterior annotations") from error
    return median, low, high, posterior


def add_posterior_support(ml_tree, bi_tree, output):
    ml = Phylo.read(ml_tree, "newick")
    bi = read_annotated_tree(bi_tree)
    ml_tips, _ = canonical_splits(ml)
    bi_tips, support = canonical_splits(bi)
    if ml_tips != bi_tips:
        raise ValueError("ML and BI trees must contain the same taxa")

    for node in ml.get_nonterminals():
        if not node.name or "/" not in node.name:
            continue
        side = frozenset(tip.name for tip in node.get_terminals())
        match = support.get(side if OUTGROUP not in side else ml_tips - side)
        posterior = f"{match.confidence:.2f}" if match and match.confidence is not None else "-"
        node.name += f"/{posterior}"
    output.parent.mkdir(parents=True, exist_ok=True)
    Phylo.write(ml, output, "newick", format_branch_length="%1.10f")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ml-tree", type=Path, required=True)
    parser.add_argument("--bi-tree", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    add_posterior_support(args.ml_tree, args.bi_tree, args.output)


if __name__ == "__main__":
    main()
