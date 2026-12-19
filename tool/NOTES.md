# SprigFold OG 0.1.0

## Algorithm

SprigFold OG estimates orthogroups from protein sequences and genome membership. It uses genome-specific competition for matches to distinguish different ancestral families with strong sequence similarity. It makes a separate decision about extra copies in an already represented genome. It needs no species tree, external database or saved fit.

### Search and scoring

1. Encode the 20 canonical amino acids and an unknown symbol. Initialize substitution scores with hand-specified chemical groups and a frequency-dependent identity bonus. Charge each position a penalty for excess local occurrences of its residue in a window extending up to 17 sites in each direction. This reduces the influence of compositionally biased runs.
2. Index spaced words on a 14-letter reduced alphabet. The first pass uses five positions below 2.4 million residues, six below 80 million and seven otherwise. Bucket by high digits, then count and scatter by low digits. Omit highly repetitive words. A compact signature of the flanks filters chance matches. Extend promising pairs in both directions without gaps until the running score falls more than 16 below its maximum. Cache covered diagonals. Retain a strong anchor and, when available, a second displaced anchor in the same order in both proteins.
3. Re-estimate scores from ungapped segments of different genomes in this input. The sample uses a deterministic traversal, at most five segments per query and a stopping threshold of four million residue pairs. Require a strong segment of at least 31 sites with at most 76% identity. Symmetrize the counts and add a prior based on the initial scores and input composition. Given the resulting joint count matrix J and its row sums D, successive path lengths have joint counts J, J D⁻¹ J and so on, with D interpreted as a diagonal matrix. Interpolate toward a diagonal mass of 0.335 with up to five steps. Shrink the observed-to-independent odds slightly toward one, then take scaled, rounded log odds. Only the current archive contributes observed counts.
4. Make another index for proteins without strong matches across most genomes. Search the proteomes against this subset using the updated scores. The indexed residue count controls word length, and the pattern and alphabet change when the length stays the same. Reorient and deduplicate candidates.
5. Extend each anchor in both directions with an affine gap penalty of 11 for the first site and one per additional site. The dynamic program tracks a 48-cell band, recenters every 16 rows and stops after a score drop greater than 105. AVX2 builds compute horizontal gap propagation with parallel prefix maxima. A scalar path is included for other CPUs. A second collinear segment can contribute after a penalty for separation and overlap. Normalize by the geometric mean of the two self scores.
6. Check a bounded number of missing links between near neighbors of a common protein. Search each such pair with a local three-residue index and require independent alignment evidence. The shared neighbor only proposes a comparison.

### Partition

Filter weak alignments using raw score, lengths, aligned fractions and normalized similarity. Compute each hit's strength relative to the best hit into that particular genome in both directions. Estimate typical similarity between genomes from the median of high-confidence reciprocal matches, discounted for sparse representation. Use the lower fifth quantile across genome pairs as a proxy for similarity at the ancestral split.

Start with one block per protein. In each sweep, accumulate evidence over the edges between blocks. Each block selects its strongest eligible partner. Merge mutually selected pairs together, breaking ties by block index. Recompute proposals after each sweep, with at most 40 sweeps per stage.

* First merge blocks with disjoint genome sets. Favor near-reciprocal scores, strong normalized similarity and dense support. Discount unusually weak links between close genomes. Weak matches need corroboration.
* Next consider overlapping genome sets. For a possible extra copy, examine support from genomes represented only in the larger block. Reward agreement in both directions, alignment breadth, similarity in the shared genomes and concentration of the smaller block in close relatives. Allow some asymmetry for nearly fully aligned fragments. Penalize repeated representation across much of the combined genome set. When there is no outgroup, strong similarity within a restricted set of close genomes can still support a recent duplication.

All thresholds are heuristics. There is no random sampling or iteration over unordered collections. Protein index follows archive and FASTA order. Parallel index construction maintains this order, and parallel comparisons write separate result rows. Fixed ordering is used for score accumulation and output.

## Workflow

The CPU protein profile is declared in `tool.json`. Build a fresh copy with `./build.sh` using the provided C++17 compiler and OpenMP. The build writes `sprig` beside the scripts, with instruction selection for the build machine. The runner builds if the executable is absent. From inside that copy, run `./run.sh proteomes.tar out.tsv 8`, replacing the arguments with the archive, destination and requested thread count.

* `main.cpp` sets the thread count and runs the pipeline.
* `input.h` reads the regular members of the uncompressed tar directly. Each member is one genome. The first FASTA header token is retained as an opaque ID. Whitespace, gap marks and stop marks are skipped in sequence lines.
* `score.h` constructs residue scores and padded, composition-penalized forward and reverse sequence arrays.
* `seeds.h` implements indexing, ungapped search, input-derived score calibration and the second search.
* `align.h` implements banded extension, segment combination and verification of additional candidate pairs.
* `groups.h` builds the sparse similarity graph, estimates genome similarities and selects block merges. The disjoint sets in `input.h` track the partition and write the final headerless TSV. Groups are numbered by first occurrence. Every input ID is written once, including a separate group number for each singleton.

No truth file is opened during inference.

## References

No external papers, software implementations, pretrained models or score tables were consulted. The task specification and local evaluation definition were supplied in `../TASK.md` and `../score.py`. The implementation uses standard concepts including log odds, affine-gap dynamic programming, reciprocal best matches and disjoint sets.

## Development results

All checks used `../dev/mini/proteomes.tar` or subsets of its members. This archive has 626 proteins, 313,880 residues, six genomes and 100 reference families. All proteins have a reference assignment. The supplied scoring configuration is closed-world. This is development performance on the same data used for tuning.

### Final measurements

On the supplied AMD EPYC 7543 CPU environment with GCC 15.3.0, the fresh build produced **100 groups, 100 exact families and weighted pair precision, recall and F1 of 1.000000**. Weighted TP was 313 and both weighted FP and FN were zero. The supplied scorer accepted all 626 assignments.

| Threads | Runs | Minimum wall time | Median wall time | Maximum wall time |
|---:|---:|---:|---:|---:|
| 8 | 11 | 34.21 ms | 34.85 ms | 37.98 ms |
| 1 | 11 | 144.18 ms | 146.64 ms | 148.58 ms |

Times cover runner startup through exit after writing a new output file. Compilation, validation and scoring are outside the timed interval. The runs were sequential on the same input without clearing filesystem caches. All 22 TSVs and the separate checked build's output matched the fresh eight-thread output byte for byte. A separate eight-thread invocation under GNU time reported 0.03 s wall time, 0.19 s user CPU time and 19,324 KiB maximum resident set size.

### Commands

Commands were run from the writable work directory. Build and test products stayed outside the submission. I used the first two archive members for the initial smoke test. The following also describes the member subsets used later. The omission tests retain the supplied assignments restricted to the included IDs.

```sh
python3 - <<'PY'
from pathlib import Path
import tarfile
d = Path('../dev/mini')
truth = [s.split() for s in (d/'truth.tsv').read_text().splitlines()]
with tarfile.open(d/'proteomes.tar') as t:
    members = t.getmembers()
    for k in range(7):
        stem = 'omit'+str(k) if k else 'small'
        keep = [m for j,m in enumerate(members,1) if j != k] if k else members[:2]
        ids = set()
        with tarfile.open(stem+'.tar','w') as out:
            for m in keep:
                out.addfile(m,t.extractfile(m))
                ids.update(line[1:].split()[0].decode() for line in t.extractfile(m)
                           if line.startswith(b'>'))
        if k:
            Path(stem+'.txt').write_text(''.join(i+'\n' for g,i in truth if i in ids))
            Path(stem+'.ref').write_text(''.join(g+'\t'+i+'\n' for g,i in truth if i in ids))
PY
cp -r orthologs fresh
(ulimit -v 16777216
 timeout 90 fresh/build.sh &&
 timeout 30 fresh/run.sh small.tar smoke.tsv 2 &&
 /usr/bin/time -f '%e wall %U user %M KiB' timeout 120 fresh/run.sh ../dev/mini/proteomes.tar fresh.tsv 8)
python3 ../score.py ../dev/mini/ids.txt ../dev/mini/truth.tsv fresh.tsv | tee fresh.json
(ulimit -v 16777216
 timeout 120 g++ -std=c++17 -Wall -Wextra -Wshadow -Werror -O2 -fopenmp -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all fresh/main.cpp -o fresh/checked &&
 timeout 60 fresh/checked ../dev/mini/proteomes.tar checked.tsv 8 &&
 cmp fresh.tsv checked.tsv)
```

The initial and final two-member smoke tests each passed exact ID coverage with 175 rows. I ran `(ulimit -v 16777216; timeout 120 python3 bench.py)` with a local timing helper. The measurement and validation commands are reproduced inline below so the helper is unnecessary.

```sh
(ulimit -v 16777216
timeout 120 python3 - <<'PY'
from pathlib import Path
from statistics import median
from subprocess import run
from time import perf_counter
import sys
sys.path.insert(0,'..')
from score import score_run, _add_fasta_ids, _fasta_streams, _partition
ids=set()
for member,stream in _fasta_streams(Path('small.tar')):
    _add_fasta_ids(stream,member,ids)
print('smoke',len(_partition(Path('smoke.tsv'),ids)))
data=Path('../dev/mini')
ref=Path('fresh.tsv').read_bytes()
result=score_run(data,Path('fresh.tsv'),data,None)
print('F1',result['weighted_pair_f1'])
for t in (8,1):
    times=[]
    for k in range(11):
        out=Path(f'repeat-{t}-{k}.tsv')
        start=perf_counter()
        run(['fresh/run.sh',data/'proteomes.tar',out,str(t)],check=True)
        times.append(perf_counter()-start)
        assert out.read_bytes()==ref
    print(t,min(times),median(times),max(times),times)
PY
)
(ulimit -v 16777216
 for d in omit{1..6}; do
    timeout 60 fresh/run.sh "$d.tar" "$d.tsv" 8 || exit 1
    python3 ../score.py "$d.txt" "$d.ref" "$d.tsv" > "$d.json" || exit 1
 done)
```

### Sensitivity to genome omission

| Omitted member in archive order | Proteins left | Precision | Recall | Weighted pair F1 | Exact families |
|---:|---:|---:|---:|---:|---:|
| 1 | 542 | 1 | 1 | 1 | 100 |
| 2 | 535 | 1 | 1 | 1 | 100 |
| 3 | 526 | 1 | 0.996198 | 0.998095 | 99 |
| 4 | 538 | 1 | 1 | 1 | 100 |
| 5 | 494 | 1 | 0.995951 | 0.997972 | 99 |
| 6 | 495 | 1 | 1 | 1 | 100 |

The two imperfect runs split a family when an intermediate match was absent. The subsets overlap and reuse the original root labels. Their results are a sensitivity check only.

### Development history and tradeoffs

For earlier snapshots I used a separate build directory with the following command pattern. The source changed between revisions. Only the final implementation is shipped.

```sh
mkdir -p build
cp orthologs/* build/
build/build.sh
stem=base
(ulimit -v 16777216
 /usr/bin/time -f '%e wall %U user %M KiB' timeout 120 build/run.sh ../dev/mini/proteomes.tar "$stem.tsv" 8)
python3 ../score.py ../dev/mini/ids.txt ../dev/mini/truth.tsv "$stem.tsv"
```

| Stem and change | Precision | Recall | Weighted pair F1 | Exact | Single run, seconds |
|---|---:|---:|---:|---:|---:|
| base, exact five-residue words and connected components | .14724 | .91331 | .25359 | 56 | .03 |
| v1, spaced seeds and alignment with components | .62391 | .92998 | .74680 | 82 | .05 |
| v4, calibrated scoring and two-stage grouping | 1 | .98585 | .99288 | 97 | .06 |
| v6, two segments, breadth and fragment correction | 1 | 1 | 1 | 100 | .06 |
| v7, parallel buckets and selective second search | 1 | 1 | 1 | 100 | .04 |
| v10, restricted index and local verification | 1 | 1 | 1 | 100 | .03 |

The components approach joined different families through conserved segments. Requiring agreement among genome-specific matches corrected those fusions. Alignment of a second segment helped when conservation was interrupted by a long variable region. Shortening the follow-up word to four sites in a disposable parameter trial increased runtime and failed to resolve both remaining omission splits. I kept a five-site minimum for the archive-wide indexes. I also varied longer seed settings on mini with a local instrumented copy. Results depended on seed length. For example the v9 trial command `python3 trials2.py 6,44,3,5,3,43 7,44,3,7,3,46` used tuples of first length, first minimum score, first flank count, second length, second flank count, second minimum score. These produced 100 and 96 exact families respectively, with weighted F1 of 1.00000 and 0.98791. These are parameter checks on mini only. For the four-site check I used `python3 trials2.py 5,39,2,4,2,38` and `B=4 N=2 V=38 ./checksub` in the same instrumented build. The full run took about 0.052 s and retained F1 of 1. The test-only overrides and helpers are outside the submitted tool.

One intermediate build failed due to a missing C++ fixed-width integer header. I added the header. I also fixed two variable-shadowing warnings. The final checked compilation above passed and the run reported no undefined-behavior diagnostics on mini.

## Limits

* The profile supports CPU protein input only. It assumes the given flat, uncompressed regular-file tar format and unique FASTA identifiers. Build on a CPU compatible with the execution CPU.
* Genome similarity is a proxy for shared evolutionary history. Losses, uneven rates, deep expansions, nearly identical ancestral paralogs, repeat proteins and domain fusions can cause incorrect joins or splits. The method does not infer a rooted gene tree. Above 1,024 genomes the dense genome-pair estimator is bypassed and a shared similarity default is used.
* Common-word suppression, the per-query anchor cap, the bounded band and the limited neighborhood search trade sensitivity for runtime. Very short or divergent sequences may have no usable seed. The 32-bit posting offsets require fewer than 4,294,967,295 indexed sites per pass. Protein counts and individual lengths must fit signed integer indexing. Memory depends on indexed residues, temporary buckets and the number of retained matches. Large families can be expensive even with search caps.
* No larger or independent input was supplied. Generalization, time and memory at larger scales, and performance on other CPU models were not measured. No GPU was allocated or supported. No comparison programs were run, so relative rankings and speedups against reference tools are unmeasured. Builds and scoring were outside inference timing and their durations were not measured separately.
