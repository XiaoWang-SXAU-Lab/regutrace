#!/usr/bin/env python3
"""Dinucleotide-preserving promoter null on a representative subset."""
import argparse
import collections
import csv
import gzip
import json
import random


def read_fasta(path):
    seqs = {}
    name = None
    buf = []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = line[1:].strip().split("|")[0]
                buf = []
            else:
                buf.append(line.strip().upper())
        if name:
            seqs[name] = "".join(buf)
    return seqs


def dinuc_shuffle(seq, rng):
    # Hierholzer Eulerian trail over the dinucleotide multigraph. This exactly
    # preserves every dinucleotide count while shuffling their order.
    edges = [seq[i:i+2] for i in range(len(seq)-1)]
    graph = collections.defaultdict(list)
    for a, b in edges:
        graph[a].append(b)
    indeg = collections.Counter(b for _, b in edges)
    outdeg = collections.Counter(a for a, _ in edges)
    starts = [n for n in graph if outdeg[n] > indeg[n]]
    start = starts[0] if starts else edges[0][0]
    stack = [start]
    circuit = []
    while stack:
        v = stack[-1]
        if graph.get(v):
            i = rng.randrange(len(graph[v]))
            u = graph[v].pop(i)
            stack.append(u)
        else:
            circuit.append(stack.pop())
    circuit.reverse()
    if len(circuit) != len(edges) + 1:
        raise RuntimeError("dinucleotide graph is disconnected")
    return "".join(n[0] for n in circuit[:-1]) + circuit[-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--promoters", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--limit", type=int, default=200,
                    help="maximum promoters to write; <= 0 means all selected")
    ap.add_argument("--min-length", type=int, default=1000,
                    help="minimum promoter length to include (default preserves 1000-bp selection)")
    ap.add_argument("--seed", type=int, default=17)
    ap.add_argument("--verify", action="store_true",
                    help="verify dinucleotide counts are preserved for every sequence")
    args = ap.parse_args()
    seqs = read_fasta(args.promoters)
    rng = random.Random(args.seed)
    candidates = [(g, s) for g, s in seqs.items() if len(s) >= args.min_length]
    selected = candidates[:args.limit] if args.limit > 0 else candidates
    verified = 0
    with open(args.out_fasta, "w") as f:
        for gene, seq in selected:
            f.write(f">{gene}\n")
            shuffled = dinuc_shuffle(seq, rng)
            if args.verify:
                before = collections.Counter(seq[i:i+2] for i in range(len(seq)-1))
                after = collections.Counter(shuffled[i:i+2] for i in range(len(shuffled)-1))
                if len(shuffled) != len(seq) or before != after:
                    raise RuntimeError(f"dinucleotide preservation failed for {gene}")
                verified += 1
            for i in range(0, len(shuffled), 80):
                f.write(shuffled[i:i+80] + "\n")
    json.dump({"promoters": len(selected), "seed": args.seed,
               "min_length": args.min_length, "limit": args.limit,
               "max_length": max((len(s) for _, s in selected), default=0),
               "min_selected_length": min((len(s) for _, s in selected), default=0),
               "dinucleotide_verified": verified if args.verify else None,
               "rule": "dinucleotide counts preserved; first base sampled from dinucleotide starts"},
              open(args.out_json, "w"), indent=2)
    print(f"wrote {len(selected)} shuffled promoters")


if __name__ == "__main__":
    main()
