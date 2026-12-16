#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["pysam>=0.22"]
# ///
"""Local server for the 3D BAM explorer: uv run server.py reads.bam [--ref ref.fa]"""
import argparse
import json
import random
import sys
import webbrowser
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import pysam

STATIC = Path(__file__).resolve().parent / "static"
MAX_WINDOW = 20_000
BASES = "ACGT"
FLAG_NAMES = [
    (0x1, "paired"), (0x2, "proper pair"), (0x4, "unmapped"), (0x8, "mate unmapped"),
    (0x10, "reverse"), (0x20, "mate reverse"), (0x40, "read1"), (0x80, "read2"),
    (0x100, "secondary"), (0x200, "QC fail"), (0x400, "duplicate"), (0x800, "supplementary"),
]


def qstr(qual, a, n):
    return "" if qual is None else pysam.qualities_to_qualitystring(qual[a:a + n])


def read_filter(q):
    min_mapq = int(q.get("min_mapq", 0))
    skip = 0x4 | 0x200
    if q.get("dup", "0") != "1":
        skip |= 0x400
    if q.get("sec", "1") != "1":
        skip |= 0x100
    if q.get("supp", "1") != "1":
        skip |= 0x800
    return lambda r: not (r.flag & skip) and r.mapping_quality >= min_mapq


def encode(r, start, end):
    """Walk the CIGAR and keep only the parts inside [start, end)."""
    seq = r.query_sequence or ""
    qual = r.query_qualities
    blocks, dels, ins, skips, clips = [], [], [], [], []
    rpos, qpos = r.reference_start, 0
    for op, n in r.cigartuples or []:
        if op in (0, 7, 8):
            s, e = max(rpos, start), min(rpos + n, end)
            if s < e:
                a = qpos + s - rpos
                blocks.append([s, e - s, seq[a:a + e - s], qstr(qual, a, e - s) if seq else ""])
            rpos += n
            qpos += n
        elif op == 1:
            if start <= rpos <= end:
                ins.append([rpos, n, seq[qpos:qpos + min(n, 50)]])
            qpos += n
        elif op in (2, 3):
            s, e = max(rpos, start), min(rpos + n, end)
            if s < e:
                (dels if op == 2 else skips).append([s, e - s])
            rpos += n
        elif op == 4:
            first = rpos - n if qpos == 0 else rpos
            s, e = max(first, start), min(first + n, end)
            if s < e and seq:
                a = qpos + s - first
                clips.append([s, seq[a:a + e - s], qstr(qual, a, e - s)])
            qpos += n
    cigar = r.cigarstring or ""
    return {
        "n": r.query_name, "f": r.flag, "q": r.mapping_quality,
        "s": r.reference_start, "e": r.reference_end,
        "cg": cigar if len(cigar) <= 60 else cigar[:57] + "...",
        "rg": r.get_tag("RG") if r.has_tag("RG") else None,
        "t": r.template_length,
        "x": int(r.is_paired and not r.mate_is_unmapped and r.next_reference_id != r.reference_id),
        "b": blocks, "d": dels, "i": ins, "k": skips, "c": clips,
    }


class Source:
    def __init__(self, bam, ref):
        self.bam = bam
        self.ref = ref
        self.fasta = pysam.FastaFile(ref) if ref else None

    def open(self):
        # pysam handles are not thread safe, so each request opens its own
        return pysam.AlignmentFile(self.bam, reference_filename=self.ref)

    def info(self, q):
        with self.open() as bam:
            try:
                mapped = {s.contig: s.mapped for s in bam.get_index_statistics()}
            except Exception:
                mapped = {}
            contigs = [{"name": n, "length": l, "mapped": mapped.get(n)}
                       for n, l in zip(bam.references, bam.lengths)]
            start = None
            for c in contigs:
                if c["mapped"] == 0:
                    continue
                r = next(bam.fetch(c["name"]), None)
                if r is not None:
                    s = max(0, r.reference_start - 50)
                    start = {"chrom": c["name"], "start": s, "end": min(c["length"], s + 1000)}
                    break
        return {"file": Path(self.bam).name, "reference": bool(self.fasta),
                "contigs": contigs, "start": start, "maxWindow": MAX_WINDOW}

    def region(self, q):
        chrom = q["chrom"]
        start = max(0, int(q["start"]))
        end = min(int(q["end"]), start + MAX_WINDOW)
        max_reads = max(1, min(int(q.get("max_reads", 3000)), 20_000))
        keep = read_filter(q)
        rng = random.Random(f"{chrom}:{start}:{end}")
        with self.open() as bam:
            end = min(end, bam.get_reference_length(chrom))
            if end <= start:
                raise ValueError("empty region")
            sample, total = [], 0
            for r in bam.fetch(chrom, start, end):
                if not keep(r):
                    continue
                total += 1
                if len(sample) < max_reads:
                    sample.append(r)
                else:
                    j = rng.randrange(total)
                    if j < max_reads:
                        sample[j] = r
            counts = [list(a) for a in bam.count_coverage(
                chrom, start, end, quality_threshold=0, read_callback=keep)]
        sample.sort(key=lambda r: r.reference_start)
        ref, ref_source = self.reference(chrom, start, end, sample, counts)
        return {
            "chrom": chrom, "start": start, "end": end, "ref": ref, "refSource": ref_source,
            "counts": counts, "total": total,
            "reads": [encode(r, start, end) for r in sample],
        }

    def reference(self, chrom, start, end, reads, counts):
        if self.fasta and chrom in self.fasta.references:
            return self.fasta.fetch(chrom, start, end).upper(), "fasta"
        n = end - start
        ref, filled = [None] * n, 0
        for r in reads:
            if filled == n:
                break
            if not r.query_sequence or not r.has_tag("MD"):
                continue
            try:
                pairs = r.get_aligned_pairs(with_seq=True)
            except ValueError:
                continue
            for _, rp, b in pairs:
                if rp is not None and b is not None and start <= rp < end and ref[rp - start] is None:
                    ref[rp - start] = b.upper()
                    filled += 1
        for i in range(n):
            if ref[i] is None:
                col = [counts[k][i] for k in range(4)]
                ref[i] = BASES[col.index(max(col))] if max(col) else "N"
        source = "MD tags" if filled == n else "MD tags + consensus" if filled else "read consensus"
        return "".join(ref), source

    def read(self, q):
        chrom, pos, name = q["chrom"], int(q["pos"]), q["name"]
        out = []
        with self.open() as bam:
            for r in bam.fetch(chrom, pos, pos + 1):
                if r.query_name != name:
                    continue
                out.append({
                    "name": name, "flag": r.flag,
                    "flags": [label for bit, label in FLAG_NAMES if r.flag & bit],
                    "chrom": r.reference_name, "pos": r.reference_start + 1, "end": r.reference_end,
                    "mapq": r.mapping_quality, "cigar": (r.cigarstring or "")[:400],
                    "length": r.query_length or r.infer_read_length(),
                    "mateChrom": r.next_reference_name if r.is_paired else None,
                    "matePos": r.next_reference_start + 1 if r.is_paired else None,
                    "tlen": r.template_length,
                    "tags": [[t, str(v)[:160]] for t, v in r.get_tags()],
                })
        return out


class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *a, **kw):
        super().__init__(*a, directory=str(STATIC), **kw)

    def do_GET(self):
        url = urlparse(self.path)
        if not url.path.startswith("/api/"):
            return super().do_GET()
        route = {"/api/info": self.server.source.info,
                 "/api/region": self.server.source.region,
                 "/api/read": self.server.source.read}.get(url.path)
        if route is None:
            return self.send_json(404, {"error": "unknown endpoint"})
        try:
            self.send_json(200, route({k: v[0] for k, v in parse_qs(url.query).items()}))
        except Exception as e:
            self.send_json(400, {"error": f"{type(e).__name__}: {e}"})

    def send_json(self, status, body):
        data = json.dumps(body, separators=(",", ":")).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def log_message(self, *args):
        pass


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bam", help="indexed BAM or CRAM")
    p.add_argument("--ref", help="indexed FASTA (needed for CRAM; improves mismatch calls)")
    p.add_argument("--port", type=int, default=8765)
    p.add_argument("--no-browser", action="store_true")
    a = p.parse_args()

    source = Source(a.bam, a.ref)
    with source.open() as bam:
        if not bam.has_index():
            sys.exit(f"{a.bam} has no index: run `samtools index {a.bam}` first")

    server = ThreadingHTTPServer(("127.0.0.1", a.port), Handler)
    server.source = source
    url = f"http://127.0.0.1:{a.port}/"
    print(f"Serving {a.bam} at {url} (Ctrl+C to stop)")
    if not a.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
