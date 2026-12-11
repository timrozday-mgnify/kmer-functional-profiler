"""2x150 pairs from whole genomes at set depths (insert N(350, 50), 0.2% substitutions, Q 'I'),
so the assembly route meets real genomic context: neighbours, paralogs, other species' homologs.
usage: gsim.py OUT_PREFIX SEED GENOME.fna:DEPTH ..."""

# ruff: noqa: SIM115

import gzip
import random
import sys

out, seed = sys.argv[1], int(sys.argv[2])
rng = random.Random(seed)
COMP = str.maketrans("ACGT", "TGCA")


def recs(p):
    name, s = None, []
    for line in open(p):
        if line[0] == ">":
            if name:
                yield name, "".join(s).upper()
            name, s = line[1:].split()[0], []
        else:
            s.append(line.strip())
    if name:
        yield name, "".join(s).upper()


def err(s):
    return "".join(
        rng.choice("ACGT".replace(c, "")) if c in "ACGT" and rng.random() < 0.002 else c for c in s
    )


n = 0
with (
    gzip.open(f"{out}_1.fq.gz", "wt", compresslevel=1) as w1,
    gzip.open(f"{out}_2.fq.gz", "wt", compresslevel=1) as w2,
):
    for arg in sys.argv[3:]:
        path, depth = arg.rsplit(":", 1)
        for _, g in recs(path):
            for _ in range(int(float(depth) * len(g) / 300)):
                ins = max(160, int(rng.gauss(350, 50)))
                if len(g) <= ins:
                    break
                i = rng.randrange(len(g) - ins)
                f = g[i : i + ins]
                if rng.random() < 0.5:
                    f = f.translate(COMP)[::-1]
                a, b = err(f[:150]), err(f[-150:].translate(COMP)[::-1])
                n += 1
                w1.write(f"@r{n}/1\n{a}\n+\n{'I' * 150}\n")
                w2.write(f"@r{n}/2\n{b}\n+\n{'I' * 150}\n")
print(n, "pairs")
