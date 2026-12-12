# Reedwarp 0.1.0

Reedwarp is a CPU mapper for one DNA library at a time. It accepts paired Illumina reads or single ONT or HiFi reads. It builds an in-memory index for each invocation.

## Algorithm

### Shared seed index

I concatenate the contigs with 1,024 N bases of padding and keep a block directory for translating positions back to contig coordinates. A rolling two-bit encoding tracks a word and its reverse complement. I hash the smaller encoding with an invertible 32-bit mix and retain changes of the minimum in a sliding window. An N breaks the window. For Illumina the word length is 15 and the window covers 7 words. For long reads these values are 16 and 11.

Workers scan overlapping reference chunks, emitting positions only inside their own chunk. They first partition by the ten high hash bits. Within each partition they count, scatter and sort small buckets. Each entry stores the coordinate with a strand bit, a hash suffix and a run length. The bucket number and suffix identify the complete seed hash. Query processing prefetches the bucket directory and then the occurrence lists.

### Paired reads

I estimate fragment size from the median and interquartile range of inward-facing matches supported by singleton seeds among the first 4,096 pairs. A fallback uses 350 and 100 bases for the center and spread. For each mate I subtract the oriented query offset from every seed hit, cluster nearby diagonals within 13 bases and keep each cluster's modal offset. The first search uses seeds with up to 32 copies. When a pair is missing or rare support is weak, I expand the search with complete occurrence lists in increasing frequency order, up to 8,192 copies per word and stopping after a list takes the total to at least 2,400 hits.

A sliding join finds inward-facing candidate pairs in the fragment window. If necessary, a placed mate guides a local 8-mer search for the other mate. Very large candidate lists are reduced to 96 pair hypotheses by combined seed support. I count mismatches with AVX2, switching to an affine-gap calculation for sufficiently high mismatch counts. Its 16 SIMD lanes represent diagonals from −7 through +8. The mismatch cost is 6 and a gap costs 9 plus its length. Traceback reconstructs the CIGAR for a selected gapped placement. I add both mate costs and a rounded penalty of 0.8 times squared standardized fragment displacement. If no acceptable pair remains, I try each mate separately.

### Evidence across reads

Reads that overlap the same donor variant can distinguish reference copies even when the reads are individually ambiguous. I defer close pairs with up to 40 competing hypotheses within 12 cost units of the best. Well separated pairs with a repetitive mate can act as fixed neighbors.

For those fragments I sample strand-aware 31-base words using a window of 9, group their fingerprints and connect hypotheses that put the same word within ten bases on the same strand. A shared word that differs from the local reference on both reads gets a much higher weight. For fragments with up to five hypotheses I also check overlapping sequences for disagreement after allowing small shifts. This creates negative weights.

I start with fixed placements at unit support and a prior proportional to exp(−0.6 times excess alignment cost) for each alternative. In 48 synchronous rounds, compatible neighbors contribute support, stronger priors receive more weight, and incompatible neighbors suppress a choice. With exactly two options an incompatible neighbor favors the other option. With more alternatives I discount each by conflict and excess cost before normalizing. I pick the highest final support. Reference order and input order stabilize the numerical reductions. I process the graph in batches when the number of stored hypotheses reaches three million.

### Long reads

I search low-frequency seeds first and increase the occurrence limit for weak or competing chains. A sliding interval over signed diagonal offsets nominates loci. Its width increases with read length and is wider for ONT. Within each locus I score increasing query and reference positions by newly covered bases, seed rarity and changes in diagonal. The recurrence checks the best prefix and a limited set of nearby predecessors. I recover additional high-frequency seeds near the selected path and chain again.

I align between exact anchors by tracking the furthest reachable query coordinate on each edit-distance diagonal. Traceback produces M, I and D runs. I extend the ends with free unused reference, reversing both strings at the left end. I compare edit costs including a soft-clip penalty for up to eight close rival chains. One primary placement represents each long read.

### MAPQ

MAPQ ranks evidence and is heuristic. For ordinary pairs I use three times the pair cost margin, capped at 60, with lower caps for weak support, high mismatch cost and truncated searches. Separate placements receive 2. Deferred pairs use 20 times the winning normalized support, capped at 19, or 22 for a support margin of at least 0.55 and a verified unique word.

For a short pair to reach 20, I require an exact observed 31-base run at the placement of at least one mate with evidence of uniqueness. I use an internal minimizer to obtain the reference occurrence list and compare 31-base contexts on both strands when needed. I conservatively skip very large lists. For long reads I scale the chain-score gap by the winning score, penalize sparse chains, and use the edit-cost margin when rivals receive full extension. For this last comparison the multipliers are 6 for ONT and 10 for HiFi, with a cap of 60.

## Workflow

- `build.sh` compiles `main.cpp` and its local headers into `reedwarp` beside the scripts. The build uses C++17, native CPU instructions, OpenMP, pthreads and the installed zlib runtime. `input.h` declares the small gzip ABI subset needed without development headers.
- `run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>` launches the program and can build a missing executable. `main.cpp` reads the single manifest row, resolves the FASTQ paths relative to the manifest, and selects the technology. `common.h` loads the FASTA, converts coordinates and writes SAM.
- `input.h` streams the named FASTQ files into reusable buffers. When there are enough threads, one reader per stream overlaps decompression with indexing and mapping. These threads come out of the supplied CPU budget. The program uses no GPU.
- `index.h` constructs the seed index. `short.h`, `align.h` and `context.h` handle short-read candidates, alignment and joint inference. `long.h` and `wave.h` handle long-read chaining and extension.
- Workers write one plain-text SAM with an SQ header and primary records. Mate suffixes are stripped and the mate bits distinguish records. SEQ and QUAL are omitted using the SAM asterisk convention. Output order can vary. No index or intermediate file persists.

## References

I used the supplied task, its algorithm hints and the supplied scorer. I used no external papers, mapper implementations or research sources. Development checks used only the supplied yeast data. The mapper reads only its input reference, manifest and named reads.

## Development results

### Full yeast library

These measurements used the 300,000 supplied 100-base pairs in `../dev/mini` with eight CPU threads. Wall times cover program startup, indexing, reads, mapping and SAM writing. The build and Python scoring were separate. The development environment could cache inputs between runs.

| Development version | Wall seconds | Best F1 | Both correct and proper |
| --- | ---: | ---: | ---: |
| Initial paired search, before pipelining | 1.42 | 0.978747 | 0.970710 |
| Pipelined input, same scoring, repeat runs | 0.53, 0.58 | 0.978747 | 0.970710 |
| Fragment estimation and confidence changes | 0.42 | 0.979074 | 0.970720 |
| First cross-read voting version | 0.48 | 0.983390 | 0.981783 |
| Final version | 0.51, 0.51, 0.51 | 0.988966 | 0.986877 |

The final three runs had peak resident sizes of 167,752, 167,932 and 172,964 KiB. The final score used all 600,000 reads. At MAPQ 8, precision was 0.994658 and recall was 0.983338. The fraction mapped was 0.999992. The wrong fraction among MAPQ 30 and above was 0.00002498. The scorer counted zero duplicates and zero unknown records.

The cross-read work costs extra time and memory. In one intermediate comparison, reducing 48 propagation rounds to 24 changed wall time from 0.51 to 0.50 seconds and reduced F1 from 0.987520 to 0.986948. I kept 48 rounds. Short timing differences on this dataset are sensitive to run-to-run variation. I used this library during tuning, so this is an in-development measurement.

### Commands

I ran these build, timed mapping and scoring commands from the writable work directory. I also used the verbose time command during development and the one-thread command for a consistency check.

```sh
mapper/build.sh
for rep in 1 2 3; do
    /usr/bin/time -f '%e real %U user %S sys %M KB' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out.sam 8
done
python3 -B -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'out.sam', '../dev/mini', 0))"
/usr/bin/time -v mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv out.sam 8
/usr/bin/time -f '%e real %U user %S sys %M KB' mapper/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv one.sam 1
```

After stabilizing graph order, the first six SAM fields agreed for all 600,000 records at one and eight threads when keyed by name and mate. That one-thread run took 2.59 seconds.

I also tested a fresh directory containing only the submission files.

```sh
cp -pR mapper preflight
preflight/build.sh
preflight/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv rebuilt.sam 8
preflight/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv serial.sam 1
```

I checked every mapped query length and reference boundary with the supplied CIGAR parser. Both rebuilt outputs matched the timed output on all 600,000 SAM record lines when keyed by name and mate.

### Other checks

I exercised the two single-end paths with the supplied first-mate file unchanged. Both produced 300,000 parseable records and mapped CIGARs consumed 100 query bases each. These are interface tests.

```sh
for tech in ont hifi; do
  printf 'sample\ttech\tfiles\nmini\t%s\t../dev/mini/reads_1.fastq.gz\n' "$tech" > "$tech.tsv"
  mapper/run.sh ../dev/mini/ref.fa "$tech.tsv" "$tech.sam" 8 || exit 1
done
python3 -B - <<'PY'
import sys
sys.path.insert(0,'..')
import score
for sample in ['ont','hifi']:
    n=0
    for line in open(sample+'.sam'):
        if line.startswith('@'): continue
        r=score.parse_record(line,n+1)
        if not r.flag&4: assert score.cigar_lengths(line.split()[5])[1]==100
        n+=1
    assert n==300000
    print(sample,n)
PY
```

I ran the following additional checks with address and undefined-behavior sanitizers. The component test was a local development helper outside the submitted tool.

```sh
g++ -std=c++17 -march=native -O1 -g -fopenmp -pthread -fsanitize=address,undefined -fno-omit-frame-pointer mapper/main.cpp -o check-final -l:libz.so.1 && ./check-final ../dev/mini/ref.fa ../dev/mini/manifest.tsv sanitized.sam 8 && ./check-final ../dev/mini/ref.fa ont.tsv sanitizedlong.sam 8 && ./check-final ../dev/mini/ref.fa hifi.tsv sanitizedhifi.sam 8
g++ -std=c++17 -O2 -march=native -I mapper -fopenmp -pthread -fsanitize=address,undefined component_check.cpp -o component_check -l:libz.so.1 && ./component_check
```

The sanitizer runs reported no errors. The component test passed 8,000 edit-distance and traceback checks against a scalar matrix using the first 2,000 first mates and their supplied development reference intervals, with both directions and both end conditions. It also passed 600 CIGAR and interval checks on unchanged reference stretches of 500, 12,000 and 95,000 bases where they fit, at the start, center and end of each contig, on both strands in both long-read modes. Of those, 586 placed exactly at the source. The other 14 selected identical 500-base copies at MAPQ 0.

## Limits

- I did not measure accuracy, time or memory on real ONT or HiFi reads. No such library was supplied. Exact reference stretches do not test noisy long reads. I did not measure the hidden sets, panel metrics or relative performance against other tools because these comparisons belong to the independent harness.
- The supported input is one manifest row with one technology. The mapper expects uppercase DNA, four-line FASTQ, inward-facing paired fragments and the specified naming scheme. It ignores base qualities. The short-read buffer supports up to 384 bases. Padded reference offsets must fit in 31 bits. The build targets an x86-64 CPU with AVX2 and an installed libz.so.1.
- Ambiguous repeats, limited coverage and shared variation between copies can mislead joint inference. Sampling, occurrence caps, graph batch and edge budgets, word fingerprints and finite alignment bands can miss alternatives. MAPQ is not a calibrated error probability. A read pair without a verified unique word can still have a strong placement below MAPQ 20.
- The long-read chain search prunes candidates. For a gap that exceeds the bounded edit search, the mapper can use approximate internal M and length-adjustment operations or soft-clip an unanchored end. Large rearrangements, chimeras and split mappings are outside the design. CIGARs are intended for placement and can differ from a full optimal alignment.
