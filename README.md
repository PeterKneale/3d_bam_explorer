# 3D BAM Explorer

Walk through an indexed BAM/CRAM as a 3D voxel world. Runs entirely on your machine: a small Python
server reads the BAM with pysam and a three.js page renders it. Data never leaves localhost.

![Pileup with coverage towers and a heterozygous 3 bp deletion](docs/screenshots/overview.png)

```sh
uv run server.py path/to/reads.bam                 # opens http://127.0.0.1:8765
uv run server.py reads.bam --ref genome.fa         # better mismatch calls; required for CRAM
uv run server.py reads.bam --port 9000 --no-browser
```

The BAM needs an index (`samtools index reads.bam`). The page loads three.js from jsDelivr, so the
browser needs internet access.

## What you are looking at

| Axis / object | Meaning |
|---|---|
| x | genomic position, one voxel per base |
| z | pileup row (reads packed like IGV), nearest the reference strip first |
| Coloured strip | reference sequence (FASTA, else MD tags, else read consensus) |
| Towers at the back | coverage; split into allele colours when ≥20% of reads disagree with the reference |
| Raised coloured voxels | mismatches; height is base quality |
| Purple posts | insertions (height grows with length) |
| White bars / teal lines | deletions / spliced or skipped (N) regions |
| Translucent voxels | soft-clipped bases |

Click a read for every record with that name (mate, supplementary), its tags and buttons to jump to
the mate or `SA` split locations. The region is kept in the URL hash so views can be bookmarked.

Controls: drag to pan, right-drag to orbit, scroll to zoom, arrows/WASD to slide, `[` `]` to move the
window. **Walk** gives a first-person fly mode (WASD, Q/E down/up, Shift fast, Esc to leave).

Windows are capped at 20 kb and 3,000 reads (reservoir-sampled, coverage still uses every read).

## Screenshots

All taken from the synthetic demo BAM below.

**SNVs.** Two heterozygous SNPs (sparse diagonals) and a homozygous one (solid red wall); the
coverage towers switch to allele colours where reads disagree with the reference.

![Heterozygous and homozygous SNVs](docs/screenshots/snvs.png)

**Mismatches only.** Hiding matching bases leaves variants standing out from sequencing noise.

![Mismatches-only view](docs/screenshots/mismatches.png)

**Read details.** Pair-orientation colouring, a 7 bp insertion (purple posts) with its hover
tooltip, and a selected read outlined with its full record and a jump-to-mate button.

![Selected read with detail panel and insertion tooltip](docs/screenshots/details.png)

**Splicing.** RNA-style reads over two exons, with the intron bridged by teal skip (N) lines.

![Spliced reads across an intron](docs/screenshots/splicing.png)

## Demo data

`demo/make_demo_bam.py` writes a synthetic `demo/demo.bam` (needs samtools) with SNPs, indels, soft
clips, discordant pairs and spliced reads on two made-up contigs:

```sh
python3 demo/make_demo_bam.py && uv run server.py demo/demo.bam
```

## Keeping genomic data out of git

BAM/CRAM/SAM, FASTQ, FASTA references, VCF/BCF and their indexes must never be committed. Three
guards enforce this:

- `.gitignore` covers those file types.
- `.githooks/pre-commit` runs `scripts/check_no_genomic_data.py`, which rejects staged files by
  extension **and** by content (so a renamed BAM or FASTA is still caught) plus anything over 5 MB.
  Enable it once per clone: `git config core.hooksPath .githooks`
- CI runs the same check on every push and pull request.
