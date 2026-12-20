"""Build the synthetic test data in tests/data: a GTF and three small cells.

Every cell is written twice, with identical content:
  unsorted/<cell>.bam  read pairs in shuffled order, each read's alignments
                       together (as STAR's unsorted output)
  sorted/<cell>.bam    the same, after `samtools sort -n`

The reads cover what umicount distinguishes: exonic, intronic and spliced
pairs on both strands, overlapping and nested genes, unmapped mates,
multimappers with and without a primary alignment, two primaries in one gene,
low mapping quality, contigs without features, discordant mates, internal
(non-UMI) reads, and UMI families with sequencing errors and tied counts.

usage: python3 make_fixtures.py <samtools>      (stdlib only; deterministic)
"""
import os
import random
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SAMTOOLS = sys.argv[1] if len(sys.argv) > 1 else "samtools"

CHROMS = [("chr1", 200000), ("chr2", 100000), ("chrUn", 50000)]
TID = {c: i for i, (c, _) in enumerate(CHROMS)}

# gene_id, name ('' for none), chrom, strand, start, end (1-based, inclusive), exons
GENES = [
    ("G01", "Alpha", "chr1", "+", 1001, 5000, [(1001, 1500), (3001, 3500), (4501, 5000)]),
    ("G02", "Beta", "chr1", "-", 8001, 12000, [(8001, 8600), (11501, 12000)]),
    ("G03", "Gamma", "chr1", "+", 10001, 11000, [(10001, 10400)]),        # inside G02, other strand
    ("G04", "Delta", "chr1", "+", 20001, 30000, [(20001, 20500), (29501, 30000)]),
    ("G05", "Epsilon", "chr1", "+", 24001, 25000, [(24001, 24500)]),      # in G04's intron
    ("G06", "Zeta", "chr1", "+", 40001, 41000, [(40001, 41000)]),
    ("G07", "Eta", "chr1", "-", 40001, 41000, [(40001, 41000)]),          # same span, other strand
    ("G08", "Theta", "chr1", "+", 50001, 52000, [(50001, 52000)]),
    ("G09", "Iota", "chr1", "+", 51001, 53000, [(51501, 53000)]),         # overlaps G08
    ("G10", "", "chr1", "+", 60001, 61000, [(60001, 60400), (60701, 61000)]),
    ("G11", "Kappa", "chr1", "-", 70001, 75000, [(70001, 70300), (72001, 72300), (74701, 75000)]),
    ("G12", "Lambda", "chr2", "+", 5001, 9000, [(5001, 5600), (8401, 9000)]),
    ("G13", "Mu", "chr2", "-", 20001, 25000, [(20001, 21000), (24001, 25000)]),
    ("G14", "Mu", "chr2", "+", 30001, 31000, [(30001, 31000)]),            # duplicate gene name
]

READLEN = 75


def write_gtf():
    with open(os.path.join(HERE, "annotation.gtf"), "w") as f:
        f.write("#!genome-build synthetic\n")
        for gid, name, chrom, strand, s, e, exons in GENES:
            nm = f' gene_name "{name}";' if name else ""
            f.write(f'{chrom}\tsim\tgene\t{s}\t{e}\t.\t{strand}\t.\tgene_id "{gid}";{nm} gene_biotype "protein_coding";\n')
            f.write(f'{chrom}\tsim\ttranscript\t{s}\t{e}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{gid}.t1";{nm}\n')
            for k, (es, ee) in enumerate(exons, 1):
                f.write(f'{chrom}\tsim\texon\t{es}\t{ee}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{gid}.t1";'
                        f'{nm} exon_number "{k}"; exon_id "{gid}.e{k}";\n')


def ref_len(cigar):
    n, total = "", 0
    for ch in cigar:
        if ch.isdigit():
            n += ch
        else:
            if ch in "MDN=X":
                total += int(n)
            n = ""
    return total


def query_len(cigar):
    n, total = "", 0
    for ch in cigar:
        if ch.isdigit():
            n += ch
        else:
            if ch in "MIS=X":
                total += int(n)
            n = ""
    return total


class Cell:
    def __init__(self, name, umilen, seed):
        self.name, self.umilen = name, umilen
        self.rng = random.Random(seed)
        self.groups = []      # list of (qname, [sam lines])
        self.used = set()

    def qname(self, umi=None):
        r = self.rng
        while True:
            # Illumina-like, with numbers of varying width so that natural and
            # ASCII name order differ
            q = f"SIM:7:FC{r.randint(1, 3)}:1:{r.choice([1101, 1102, 2101])}:{r.randint(1, 30000)}:{r.randint(1, 30000)}"
            if q not in self.used:
                self.used.add(q)
                return q + (f"_{umi}" if umi else "")

    def umi(self):
        return "".join(self.rng.choice("ACGT") for _ in range(self.umilen))

    def mutate(self, umi, n=1):
        u = list(umi)
        for p in self.rng.sample(range(len(u)), n):
            u[p] = self.rng.choice([b for b in "ACGTN" if b != u[p]])
        return "".join(u)

    # one SAM line; mate fields given explicitly
    def line(self, q, flag, chrom, pos, mapq, cigar, mchrom, mpos, tags):
        if flag & 0x4:
            seq_len = READLEN
            cig = "*"
        else:
            seq_len = query_len(cigar)
            cig = cigar
        rname = chrom if chrom else "*"
        rnext = "*" if not mchrom else ("=" if mchrom == chrom else mchrom)
        seq = ("ACGTTGCA" * 20)[:seq_len]
        return "\t".join(map(str, [q, flag, rname, pos if chrom else 0, mapq if not flag & 0x4 else 0, cig,
                                    rnext, mpos if mchrom else 0, 0, seq, "I" * seq_len] + tags))

    def pair_lines(self, q, a1, a2, primary=True, nh=1, hi=1, mapq=255, r2_first=False):
        """a1/a2: (chrom, pos, cigar, reverse) or None for unmapped."""
        sec = 0 if primary else 0x100
        lines = []
        for which, (me, mate) in ((0x40, (a1, a2)), (0x80, (a2, a1))):
            flag = 0x1 | which | sec
            if me is None:
                flag |= 0x4
            if mate is None:
                flag |= 0x8
            if me is not None and mate is not None:
                flag |= 0x2
            if me is not None and me[3]:
                flag |= 0x10
            if mate is not None and mate[3]:
                flag |= 0x20
            # an unmapped read is placed at its mate, as aligners do
            place = me if me is not None else mate
            mplace = mate if mate is not None else me
            chrom, pos = (place[0], place[1]) if place else (None, 0)
            mchrom, mpos = (mplace[0], mplace[1]) if mplace else (None, 0)
            cigar = me[2] if me is not None else "*"
            tags = [f"NH:i:{nh}", f"HI:i:{hi}"]
            lines.append(self.line(q, flag, chrom, pos, mapq, cigar, mchrom, mpos, tags))
        if r2_first:
            lines.reverse()
        return lines

    def add(self, q, lines):
        self.groups.append((q, lines))

    def proper(self, chrom, pos, strand_plus, insert=None, c1=None, c2=None):
        """R1 at pos on the given strand (sense for UMI reads), R2 downstream on the other."""
        r = self.rng
        c1 = c1 or f"{READLEN}M"
        c2 = c2 or f"{READLEN}M"
        insert = insert or r.randint(150, 400)
        if strand_plus:
            return (chrom, pos, c1, False), (chrom, pos + insert - ref_len(c2), c2, True)
        return (chrom, pos, c1, True), (chrom, max(1, pos - insert + ref_len(c1)), c2, False)

    def write(self):
        rng = self.rng
        order = self.groups[:]
        rng.shuffle(order)
        header = "@HD\tVN:1.6\tSO:unsorted\n" + "".join(f"@SQ\tSN:{c}\tLN:{l}\n" for c, l in CHROMS)
        sam = os.path.join(HERE, f"{self.name}.sam")
        with open(sam, "w") as f:
            f.write(header)
            for _, lines in order:
                f.write("\n".join(lines) + "\n")
        os.makedirs(os.path.join(HERE, "unsorted"), exist_ok=True)
        os.makedirs(os.path.join(HERE, "sorted"), exist_ok=True)
        unsorted = os.path.join(HERE, "unsorted", f"{self.name}.bam")
        subprocess.run([SAMTOOLS, "view", "--no-PG", "-b", "-o", unsorted, sam], check=True)
        subprocess.run([SAMTOOLS, "sort", "--no-PG", "-n", "-o", os.path.join(HERE, "sorted", f"{self.name}.bam"),
                        unsorted], check=True)
        if self.name == "cellA":
            # invalid input: one read's two mates far apart in the file
            os.makedirs(os.path.join(HERE, "invalid"), exist_ok=True)
            with open(sam, "w") as f:
                f.write(header)
                moved = None
                for _, lines in order:
                    if moved is None and len(lines) == 2:
                        moved = lines[1]
                        lines = lines[:1]
                    f.write("\n".join(lines) + "\n")
                f.write(moved + "\n")
            subprocess.run([SAMTOOLS, "view", "--no-PG", "-b", "-o", os.path.join(HERE, "invalid", "split_read.bam"), sam],
                           check=True)
        os.remove(sam)


def exonic_pos(rng, gene, spliced=False):
    gid, name, chrom, strand, s, e, exons = gene
    es, ee = rng.choice(exons)
    return rng.randint(es, max(es, ee - READLEN))


def build(cell):
    r = cell.rng
    plus = {g[0]: g[3] == "+" for g in GENES}
    gene = {g[0]: g for g in GENES}

    # UMI families: a true UMI with several reads, plus 1-mismatch error copies
    # with fewer reads, in exons on the sense strand
    for g in GENES:
        gid, _, chrom, strand, s, e, exons = g
        for _ in range(r.randint(3, 12)):
            true = cell.umi()
            n_true = r.choice([1, 1, 2, 3, 5, 8, 20])
            members = [(true, n_true)]
            for _ in range(r.choice([0, 0, 1, 2])):
                members.append((cell.mutate(true), r.choice([1, 1, 2, n_true])))
            if r.random() < 0.2:
                members.append((cell.mutate(true, 2), 1))
            for u, n in members:
                for _ in range(n):
                    pos = exonic_pos(r, g)
                    a1, a2 = cell.proper(chrom, pos, plus[gid])
                    q = cell.qname(u)
                    cell.add(q, cell.pair_lines(q, a1, a2, r2_first=r.random() < 0.1))

    # tie chains: X and Y one mismatch apart, Z one mismatch from Y only, one
    # read each. The result depends on which of X and Y is seeded first, i.e. on
    # the order of their reads' names.
    for gid in ("G01", "G04", "G12"):
        g = gene[gid]
        for _ in range(4):
            x = cell.umi()
            y = cell.mutate(x)
            z = list(y)
            p = next(i for i in range(len(x)) if x[i] == y[i])
            z[p] = next(b for b in "ACGT" if b != y[p])
            for u in (x, y, "".join(z)):
                a1, a2 = cell.proper(g[2], exonic_pos(r, g), plus[gid])
                q = cell.qname(u)
                cell.add(q, cell.pair_lines(q, a1, a2))

    # intronic and spliced UMI reads
    for gid, intr in (("G01", (1600, 2900)), ("G04", (21000, 23500)), ("G11", (70400, 71900))):
        g = gene[gid]
        for _ in range(15):
            a1, a2 = cell.proper(g[2], r.randint(*intr), plus[gid])
            q = cell.qname(cell.umi())
            cell.add(q, cell.pair_lines(q, a1, a2))
    for gid, (ex1_end, ex2_start) in (("G01", (1500, 3001)), ("G04", (20500, 29501)), ("G12", (5600, 8401))):
        g = gene[gid]
        for _ in range(10):
            left = r.randint(20, 55)
            cig = f"{left}M{ex2_start - ex1_end - 1}N{READLEN - left}M"
            a1 = (g[2], ex1_end - left + 1, cig, False)
            a2 = (g[2], ex2_start + r.randint(50, 300), f"{READLEN}M", True)
            q = cell.qname(cell.umi())
            cell.add(q, cell.pair_lines(q, a1, a2))

    # internal reads (no UMI), either orientation, some with clips and indels
    cigars = [f"{READLEN}M", f"5S{READLEN - 5}M", f"30M2I{READLEN - 32}M", f"30M3D{READLEN - 30}M", f"{READLEN - 4}M4S"]
    for _ in range(400):
        g = r.choice(GENES)
        pos = r.randint(g[4], g[5] - READLEN)
        a1, a2 = cell.proper(g[2], pos, r.random() < 0.5, c1=r.choice(cigars), c2=r.choice(cigars))
        q = cell.qname()
        cell.add(q, cell.pair_lines(q, a1, a2))

    # UMI reads on the antisense strand (counted only when strand is ignored)
    for gid in ("G01", "G02", "G06", "G11"):
        g = gene[gid]
        for _ in range(8):
            a1, a2 = cell.proper(g[2], exonic_pos(r, g), not plus[gid])
            q = cell.qname(cell.umi())
            cell.add(q, cell.pair_lines(q, a1, a2))

    # overlapping genes: G06/G07 (same span, opposite strands), G08/G09, G02/G03
    for pos, sp in ((40200, True), (40500, False), (51600, True), (51200, True), (10100, True), (10100, False)):
        for umi in (True, False):
            for _ in range(5):
                a1, a2 = cell.proper("chr1", pos + r.randint(0, 100), sp, insert=200)
                q = cell.qname(cell.umi() if umi else None)
                cell.add(q, cell.pair_lines(q, a1, a2))

    # intergenic, and a contig without features
    for chrom, lo, hi in (("chr2", 40000, 90000), ("chr1", 100000, 190000), ("chrUn", 1000, 40000)):
        for umi in (True, False):
            for _ in range(10):
                a1, a2 = cell.proper(chrom, r.randint(lo, hi), r.random() < 0.5)
                q = cell.qname(cell.umi() if umi else None)
                cell.add(q, cell.pair_lines(q, a1, a2))

    # unmapped: both mates, or one
    for _ in range(15):
        umi = cell.umi() if r.random() < 0.6 else None
        q = cell.qname(umi)
        kind = r.randint(0, 2)
        g = r.choice(GENES)
        a1, a2 = cell.proper(g[2], exonic_pos(r, g), plus[g[0]])
        if kind == 0:
            a1 = a2 = None
        elif kind == 1:
            a2 = None
        else:
            a1 = None
        cell.add(q, cell.pair_lines(q, a1, a2))

    # low mapping quality (dropped with --min_read_mapQ 3)
    for _ in range(20):
        g = r.choice(GENES)
        a1, a2 = cell.proper(g[2], exonic_pos(r, g), plus[g[0]])
        q = cell.qname(cell.umi() if r.random() < 0.5 else None)
        cell.add(q, cell.pair_lines(q, a1, a2, mapq=r.choice([0, 1, 3])))

    # multimappers: a primary plus secondaries; only secondaries; two primaries
    # in the same exon (umite picks one at random: same result either way)
    for kind in ("one_primary", "no_primary", "two_primaries_same_gene"):
        for _ in range(12):
            umi = cell.umi() if r.random() < 0.6 else None
            q = cell.qname(umi)
            ga, gb = r.sample(GENES, 2)
            if kind == "two_primaries_same_gene":
                gb = ga
                es, ee = ga[6][0]
                pa = r.randint(es, max(es, ee - 300))
                hits = [cell.proper(ga[2], pa, plus[ga[0]], insert=200),
                        cell.proper(ga[2], pa + 20, plus[ga[0]], insert=200)]
                prim = [True, True]
            else:
                hits = [cell.proper(ga[2], exonic_pos(r, ga), plus[ga[0]]),
                        cell.proper(gb[2], exonic_pos(r, gb), plus[gb[0]])]
                prim = [kind == "one_primary", False]
            lines = []
            for k, ((a1, a2), p) in enumerate(zip(hits, prim), 1):
                lines += cell.pair_lines(q, a1, a2, primary=p, nh=2, hi=k, mapq=3)
            cell.add(q, lines)

    # discordant mates on different chromosomes
    for _ in range(8):
        ga, gb = GENES[0], GENES[11]
        a1 = (ga[2], exonic_pos(r, ga), f"{READLEN}M", False)
        a2 = (gb[2], exonic_pos(r, gb), f"{READLEN}M", True)
        q = cell.qname(cell.umi() if r.random() < 0.5 else None)
        cell.add(q, cell.pair_lines(q, a1, a2))


def main():
    write_gtf()
    for name, umilen, seed in (("cellA", 10, 1), ("cellB", 10, 2), ("cellC", 8, 3)):
        c = Cell(name, umilen, seed)
        build(c)
        c.write()


if __name__ == "__main__":
    main()
