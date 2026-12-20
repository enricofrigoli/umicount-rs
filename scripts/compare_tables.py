"""Compare two umite count tables (samples x features) value by value.

usage: compare_tables.py reference.tsv candidate.tsv [--strip-suffix SUFFIX ...]

Rows are matched by sample name, after removing any of the given suffixes (so
"cell_Aligned.qn_sorted.bam" and "cell_Aligned.out.bam" can be matched);
columns by header. Exits 1 if anything differs.
"""
import argparse
import sys


def load(path, suffixes):
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")[1:]
        rows = {}
        for line in f:
            parts = line.rstrip("\n").split("\t")
            name = parts[0]
            for s in suffixes:
                if name.endswith(s):
                    name = name[: -len(s)]
                    break
            if name in rows:
                sys.exit(f"{path}: sample {name} appears twice")
            rows[name] = dict(zip(header, parts[1:]))
    return header, rows


def main():
    p = argparse.ArgumentParser()
    p.add_argument("reference")
    p.add_argument("candidate")
    p.add_argument("--strip-suffix", action="append", default=[])
    a = p.parse_args()
    ha, ra = load(a.reference, a.strip_suffix)
    hb, rb = load(a.candidate, a.strip_suffix)
    problems = 0
    if ha != hb:
        print(f"columns differ: {len(ha)} vs {len(hb)}" + (" (same set, other order)" if set(ha) == set(hb) else ""))
        problems += 1
    only_a, only_b = sorted(set(ra) - set(rb)), sorted(set(rb) - set(ra))
    if only_a or only_b:
        print(f"samples only in reference: {len(only_a)} {only_a[:5]}; only in candidate: {len(only_b)} {only_b[:5]}")
        problems += 1
    in_b = set(hb)
    cols = [c for c in ha if c in in_b]
    values = diff = 0
    worst = []
    for s in sorted(set(ra) & set(rb)):
        d = sum(ra[s][c] != rb[s][c] for c in cols)
        values += len(cols)
        diff += d
        if d:
            worst.append((d, s))
    print(f"{len(set(ra) & set(rb))} samples x {len(cols)} columns: {values} values compared, {diff} differ")
    for d, s in sorted(worst, reverse=True)[:10]:
        print(f"  {s}: {d} values differ")
    sys.exit(1 if problems or diff else 0)


if __name__ == "__main__":
    main()
