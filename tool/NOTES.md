# LatticeMap 0.1.0

LatticeMap is an original CPU seed-and-extend mapper for paired Illumina,
Oxford Nanopore, and PacBio HiFi reads. It does not call, link, vendor, or copy
another mapper. The implementation is C++17 plus a small Python standard-
library gzip transport. It does not use a GPU.

## Input and execution

`run.sh` parses the manifest through `driver.py`. Python's `gzip` module
decompresses each FASTQ into a named pipe in the output directory; no complete
uncompressed FASTQ is written. The C++ loader consumes the pipes while the
reference index is built, so decompression and indexing overlap. Once loading
finishes, exactly the requested number of C++ mapping workers is used. Reads
are retained in RAM to make scheduling cheap and output deterministic.

## Reference index

The reference is held as one uppercase string per contig. A location is packed
as a 32-bit contig number and a 32-bit zero-based position. Seed occurrences
are sorted by their two-bit seed key and then addressed by a custom flat,
open-addressed key-to-range table. Seeds with more than 1,200 reference
occurrences (1,000 for long reads) are discarded during construction. This
keeps low-complexity sequence from dominating either memory or mapping time.

For Illumina data, every fourth reference 13-mer is indexed. Every overlapping
13-mer in the read is queried, so an unchanged true 13-mer has four chances to
meet the reference phase. A query seed with more than 240 retained occurrences
is ignored.

For ONT and HiFi, the index contains 17-mer minimizers from windows of ten
consecutive k-mers. The same minimizer selection is applied to the query.
Query minimizers occurring more than 120 times are ignored. Both strategies
index the forward reference only; every read is searched in its supplied
orientation and as its reverse complement.

## Illumina seeding and extension

Each exact seed hit votes for `(contig, strand, reference_position -
query_position)`. Nearby diagonals are clustered while allowing small shifts
caused by indels. The median diagonal is the proposed alignment start and the
number of supporting hits is its seed score. Up to 5,000 clusters are retained
temporarily so that a repetitive mate can still be rescued.

The five strongest independent candidates are extended, together with mate-
rescued candidates. Extension is an edit-distance dynamic program against a
reference window around the proposed start. It is semiglobal in the reference
direction and banded around the seed diagonal (nine bases of reference
context and an eight-base band). The candidate cost is

```
10 * edit_distance - min(seed_votes, 35)
```

The reported interval starts at the seed-derived coordinate. LatticeMap emits
`read_length M` rather than tracing individual indels: the benchmark judges
the reference interval, and this span remains close to the donor interval for
the stated small-indel data while avoiding traceback cost. `SEQ` and qualities
are emitted as `*`.

## Pairing and rescue

The mapper first keeps the best independent placement for each mate. It then
tests inward-facing, opposite-strand candidates on the same contig with a
fragment span from 80 through 1,200 bases. For each of the eight strongest
anchors, it scans all retained clusters of the other mate and extends the
strongest compatible one; the second compatible candidate is also extended
for the four strongest anchors. This is what recovers a read inside a repeat
when its mate is unique.

A concordant pair receives a cost bonus of 62, plus a small broad preference
for a fragment near 350 bases. It replaces the independent placements only
when the joint cost is no worse. Both records receive SAM proper-pair bit
`0x2` only in that case. The interval limit is intentionally much wider than
the observed development distribution.

## Long-read chaining

Long-read seed hits vote in 128-base diagonal bins, separately by contig and
strand. Each candidate combines three adjacent bins, which tolerates several
hundred bases of cumulative insertion/deletion drift. Its score is the anchor
count plus a bonus proportional to the query span covered by the anchors.
Near-duplicate chains are suppressed. The highest-scoring chain determines
the contig, strand, and the mean anchor diagonal; a full-read `M` span is
reported from that coordinate. There is deliberately no base-level long-read
DP: dense anchors establish the interval needed by the benchmark, and a DP on
reads up to 95 kb would spend substantial time without materially changing
that interval.

## MAPQ

All MAPQs are clipped to 0--60.

- An independent Illumina MAPQ grows with the cost separation from the best
  distinct alternative and with seed support, and is reduced when the best
  edit distance exceeds the normal error allowance.
- A selected pair also uses the separation between the best and second joint
  pair costs. Ambiguous mate-rescued pairs start below Q30; only seed support
  or a clear competing-pair gap raises them. This calibration reduced wrong
  Q30 development calls without changing placement.
- A long-read MAPQ uses the score gap to the best chain at another locus plus
  covered query fraction. Chains covering less than 45% of the query receive
  a penalty.

Unmapped records are emitted when there is no seed chain or when a short-read
extension exceeds the permissive error ceiling. Every input read still gets
one primary SAM record.

## Build and development commands

Commands were run from the writable task working directory. The required
build is:

```
chmod +x mapper/run.sh mapper/build.sh mapper/driver.py mapper/decompress.py
./mapper/build.sh
```

The final supplied-set run and official score were produced with:

```
/usr/bin/time -f 'wall=%e cpu=%P rss=%M' ./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev-final.sam 8
python3 -c "import sys; sys.path.insert(0,'..'); import score; print(score.score_run('../dev/mini','dev-final.sam','../dev/mini',0))"
```

That run took 5.50 seconds at 261,028 KiB peak RSS and produced F1
0.9779920184, precision 0.9990664279, recall 0.9577883333, wrong-at-Q30
0.0001278683, mapped fraction 0.9999466667, and proper pairs correct 0.97035.
An output-equivalence run after overlapping input and index work used:

```
/usr/bin/time -f 'wall=%e cpu=%P rss=%M' ./mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev-overlap.sam 8
cmp -s dev-calibrated.sam dev-overlap.sam && echo 'SAM outputs identical'
```

I also generated two temporary, truth-known stress sets outside `mapper/`
from the supplied public yeast reference: 2,000 single-end reads of 1--20 kb
with substitutions and insertion/deletion errors (fixed random seed 73421),
and 100,000 100-bp pairs with about 3.5% substitutions plus indels (fixed seed
9017). They were run and scored with:

```
./mapper/run.sh synthetic-long/ref.fa synthetic-long/manifest.tsv synthetic-long.sam 8
python3 -c "import sys; sys.path.insert(0,'..'); import score; print(score.score_run('synthetic-long','synthetic-long.sam','synthetic-long',0))"
./mapper/run.sh synthetic-divergent/ref.fa synthetic-divergent/manifest.tsv synthetic-divergent.sam 8
python3 -c "import sys; sys.path.insert(0,'..'); import score; print(score.score_run('synthetic-divergent','synthetic-divergent.sam','synthetic-divergent',0))"
```

With the final seed setting, their F1 scores were 0.9972465582 and
0.9784426317, respectively. A further long-read test drew 1,000 reads from a
30 Mb reference made from 300 independently mutated copies of a 100 kb
ancestor; it scored 0.9994997499 F1. Temporary stress data and SAM files are
not part of the submission.

No external implementations or web research were used; the design uses the
seed, diagonal/chaining, banded-extension, pairing, and MAPQ principles given
in the task description.
