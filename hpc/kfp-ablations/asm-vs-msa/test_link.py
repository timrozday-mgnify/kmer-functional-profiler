"""polish() and linked() on toy molecules: python test_link.py"""

from methods import linked, polish

s = "AAAAAAAAAA"
# column 2 is wrong in call's consensus: 3 of 4 molecules show C
assert polish(s, [{2: ("C",)}, {2: ("C",)}, {2: ("C",)}, {2: ("A",)}]) == ("AACAAAAAAA", 1)
assert polish(s, [{2: ("C",)}, {2: ("A",)}])[1] == 0  # a tie is not a majority
assert polish(s, [{2: ("C",)}])[1] == 0  # one molecule is not enough

main = [{c: "A" for c in range(10)} for _ in range(8)]
err = [{**main[0], 1: "G"}, {**main[0], 1: "G"}, {**main[0], 7: "T"}]
snv = [{**main[0], 5: "C"} for _ in range(3)]  # a real SNV on the main haplotype
rel = [{**main[0], 3: "G", 8: "C"} for _ in range(3)]  # a relative: linked differences
part = [{3: "G", 4: "A"}]  # a relative's molecule covering only one of its differences
reads = main + err + snv + rel + part
off = linked(reads, s)
n = len(main) + len(err) + len(snv)
assert off == set(range(n, n + 4)), off
print("ok")
