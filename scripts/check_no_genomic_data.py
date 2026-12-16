#!/usr/bin/env python3
"""Block reads, alignments, reference genomes and variant files from git: staged files, or all tracked with --all."""
import re
import subprocess
import sys
import zlib

EXT = re.compile(
    r"\.(bam|bai|csi|cram|crai|sam|fastq|fq|fa|fasta|fna|fas|ffn|frn|fai|gzi|dict|2bit|vcf|bcf|tbi)"
    r"(\.(gz|bgz|bz2|xz|zst))?$",
    re.I,
)
MAX_BYTES = 5 * 1024 * 1024
DNA = re.compile(rb"^[ACGTNacgtn]{20,}\r?$")
MAGIC = {b"BAM\x01": "BAM", b"BAI\x01": "BAM index", b"CSI\x01": "CSI index", b"CRAM": "CRAM", b"BCF": "BCF"}


def git(*args):
    return subprocess.run(["git", *args], check=True, capture_output=True).stdout


def sniff(data):
    if data[:2] == b"\x1f\x8b":
        try:
            data = zlib.decompressobj(31).decompress(data[:1 << 16], 1 << 16)
        except zlib.error:
            return None
    for magic, kind in MAGIC.items():
        if data.startswith(magic):
            return kind
    if data.startswith((b"@HD\t", b"@SQ\t")):
        return "SAM"
    if data.startswith(b"##fileformat=VCF"):
        return "VCF"
    lines = data[:8192].split(b"\n")
    if len(lines) > 1 and lines[0].startswith(b">") and DNA.match(lines[1]):
        return "FASTA"
    if len(lines) > 2 and lines[0].startswith(b"@") and DNA.match(lines[1]) and lines[2].startswith(b"+"):
        return "FASTQ"
    return None


def main():
    all_files = "--all" in sys.argv[1:]
    names = git("ls-files", "-z") if all_files else git("diff", "--cached", "--name-only", "-z", "--diff-filter=ACMR")
    problems = []
    for path in filter(None, names.decode().split("\0")):
        spec = path if all_files else f":{path}"
        if EXT.search(path):
            problems.append((path, "genomic data file extension"))
            continue
        size = int(git("cat-file", "-s", f"HEAD:{path}" if all_files else spec))
        if size > MAX_BYTES:
            problems.append((path, f"{size / 1e6:.1f} MB, over the {MAX_BYTES // 2**20} MB limit"))
            continue
        kind = sniff(git("cat-file", "blob", f"HEAD:{path}" if all_files else spec))
        if kind:
            problems.append((path, f"contents look like {kind}"))
    if problems:
        print("Refusing genomic data in git (reads, alignments, references, variants):", file=sys.stderr)
        for path, why in problems:
            print(f"  {path}: {why}", file=sys.stderr)
        print("Keep these files outside the repository.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
