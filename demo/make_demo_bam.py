"""Write a small synthetic BAM + FASTA (demo.bam, demo.fa) with known SNPs, indels, clips and splicing."""
import random
import subprocess
from pathlib import Path

OUT = Path(__file__).resolve().parent
rng = random.Random(7)
READ_LEN = 100


def rand_seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))


REF = {"synth1": rand_seq(30_000), "synth2": rand_seq(6_000)}


def alt_of(b):
    return rng.choice([x for x in "ACGT" if x != b])


# variants on synth1: (pos, kind, payload, hom)
VARIANTS = {
    1000: ("snp", alt_of(REF["synth1"][1000]), False),
    1050: ("snp", alt_of(REF["synth1"][1050]), False),
    1200: ("snp", alt_of(REF["synth1"][1200]), True),
    1400: ("del", 3, False),
    1600: ("ins", "GATTACA", False),
    1800: ("del", 12, True),
}
EXONS = [(500, 800), (1500, 1800), (2600, 2900)]  # synth2, spliced reads


def build_read(chrom, pos, hap_alt, spliced=False):
    """Return (cigar ops, query seq, quals) for a read starting at ref pos."""
    ref = REF[chrom]
    ops, seq, qual = [], [], []

    def op(c, n=1):
        if ops and ops[-1][0] == c:
            ops[-1][1] += n
        else:
            ops.append([c, n])

    if rng.random() < 0.1:
        k = rng.randint(5, 25)
        op("S", k)
        seq += rand_seq(k)
        qual += [rng.randint(5, 20)] * k
    p = pos
    while len(seq) < READ_LEN and p < len(ref):
        if spliced:
            ex = next((e for e in EXONS if e[0] <= p < e[1]), None)
            if ex is None:
                nxt = next((e for e in EXONS if e[0] > p), None)
                if nxt is None:
                    break
                op("N", nxt[0] - p)
                p = nxt[0]
                continue
        v = VARIANTS.get(p) if chrom == "synth1" and (hap_alt or False) else None
        if chrom == "synth1" and p in VARIANTS and VARIANTS[p][2]:
            v = VARIANTS[p]
        if v and v[0] != "snp" and not (ops and ops[-1][0] == "M"):
            v = None
        if v and v[0] == "del":
            op("D", v[1])
            p += v[1]
            continue
        if v and v[0] == "ins":
            op("I", len(v[1]))
            seq += v[1]
            qual += [35] * len(v[1])
        base = v[1] if v and v[0] == "snp" else ref[p]
        q = rng.randint(28, 40)
        if rng.random() < 0.005:
            base, q = alt_of(base), rng.randint(3, 12)
        op("M")
        seq.append(base)
        qual.append(q)
        p += 1
    return ops, "".join(seq), qual, p


def sam_record(name, flag, chrom, pos, mapq, ops, seq, qual, mchrom, mpos, tlen, rg):
    cig = "".join(f"{n}{c}" for c, n in ops)
    q = "".join(chr(x + 33) for x in qual)
    return f"{name}\t{flag}\t{chrom}\t{pos + 1}\t{mapq}\t{cig}\t{mchrom}\t{mpos + 1}\t{tlen}\t{seq}\t{q}\tRG:Z:{rg}"


def main():
    lines = ["@HD\tVN:1.6\tSO:unsorted"]
    lines += [f"@SQ\tSN:{c}\tLN:{len(s)}" for c, s in REF.items()]
    lines += ["@RG\tID:lib1\tSM:demo", "@RG\tID:lib2\tSM:demo"]
    i = 0
    # paired DNA reads over synth1:500-4000 (~40x)
    for _ in range(1500):
        frag = rng.randint(250, 450)
        f = rng.randint(400, 4000)
        hap = rng.random() < 0.5
        o1, s1, q1, _ = build_read("synth1", f, hap)
        r2 = f + frag - READ_LEN
        o2, s2, q2, _ = build_read("synth1", r2, hap)
        mapq = 0 if rng.random() < 0.05 else 60
        dup = 0x400 if rng.random() < 0.03 else 0
        rg = rng.choice(["lib1", "lib2"])
        name = f"demo_frag_{i:05d}"
        i += 1
        if rng.random() < 0.5:
            fl1, fl2 = 99, 147
        else:
            fl1, fl2 = 163, 83
        lines.append(sam_record(name, fl1 | dup, "synth1", f, mapq, o1, s1, q1, "=", r2, frag, rg))
        lines.append(sam_record(name, fl2 | dup, "synth1", r2, mapq, o2, s2, q2, "=", f, -frag, rg))
    # a few discordant pairs whose mates map to synth2
    for _ in range(15):
        f = rng.randint(2950, 3050)
        o1, s1, q1, _ = build_read("synth1", f, False)
        m = rng.randint(4000, 4100)
        o2, s2, q2, _ = build_read("synth2", m, False)
        name = f"demo_frag_{i:05d}"
        i += 1
        lines.append(sam_record(name, 65, "synth1", f, 40, o1, s1, q1, "synth2", m, 0, "lib1"))
        lines.append(sam_record(name, 145, "synth2", m, 40, o2, s2, q2, "synth1", f, 0, "lib1"))
    # single-end spliced reads over synth2 exons
    for _ in range(400):
        ex = rng.choice(EXONS)
        start = rng.randint(ex[0], ex[1] - 20)
        ops, seq, qual, _ = build_read("synth2", start, False, spliced=True)
        if len(seq) < READ_LEN:
            continue
        fl = 16 if rng.random() < 0.5 else 0
        name = f"demo_rna_{i:05d}"
        i += 1
        lines.append(sam_record(name, fl, "synth2", start, 255, ops, seq, qual, "*", -1, 0, "lib2"))

    fa = OUT / "demo.fa"
    fa.write_text("".join(f">{c}\n" + "\n".join(s[j:j + 60] for j in range(0, len(s), 60)) + "\n"
                          for c, s in REF.items()))
    sam = OUT / "demo.sam"
    sam.write_text("\n".join(lines) + "\n")
    bam = OUT / "demo.bam"
    run = lambda *a: subprocess.run(a, check=True)
    run("samtools", "faidx", str(fa))
    run("sh", "-c", f"samtools sort -O sam '{sam}' | samtools calmd -b - '{fa}' > '{bam}' 2>/dev/null")
    run("samtools", "index", str(bam))
    sam.unlink()
    print(f"wrote {bam} and {fa}")


if __name__ == "__main__":
    main()
