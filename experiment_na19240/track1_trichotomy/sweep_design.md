# Sweep design

Prototype 2 measured pairwise Jaccard 0.941 *within* minimap2 settings vs 0.498 *across*
aligner families. Budget is therefore weighted toward tool diversity, not preset diversity:
**9 minimap2 settings + 3 MUMmer4 settings + 2 external arbiters we did not compute.**

## Family A — minimap2 2.31 (9 settings submitted, 8 effective; presets on both haplotypes, parameter variants maternal-only)

| id | options | axis probed |
|---|---|---|
| mm_asm5      | `-x asm5`                       | preset: ~0.1% divergence termination |
| mm_asm10     | `-x asm10`                      | preset: ~1% |
| mm_asm20     | `-x asm20`                      | preset: ~5% — the one that should matter for YRI vs CHM13 |
| mm_asm10_z2  | `-x asm10 -z 200,100`           | z-drop lowered: earlier truncation |
| mm_asm10_z10 | `-x asm10 -z 2000,1000`         | z-drop raised: long-gap permissive |
| mm_asm10_r5k | `-x asm10 -r 5000,50000`        | chaining bandwidth narrowed |
| mm_asm10_r1M | `-x asm10 -r 100000,1000000`    | chaining bandwidth widened (long-gap permissive) |
| mm_asm10_N50 | `-x asm10 -N 50 -p 0.1`         | secondary reporting deepened (populates s2) |
| mm_asm20_z10 | `-x asm20 -z 2000,1000`         | most permissive combination |

All with `-c --cs -t 9 --secondary=yes -o <paf>`; `-c` forces base-level alignment so `de`
(gap-compressed divergence) and CIGAR are emitted. Output PAF, parsed for
`tp:A` (primary/secondary), `s1`, `s2`, `de`, `NM`, `cm`, MAPQ.

`-N`/`-p` are varied deliberately: `s2` is only populated when a secondary chain is retained,
so the default `-N 5 -p 0.8` under-reports competitors. `mm_asm10_N50` is the setting used to
*measure* the ambiguity axis; the others are used to measure *placement stability*.

## Family B — MUMmer4 nucmer (3 filter settings; MATERNAL haplotype only, chr16 + chr20 only)

A genuinely different algorithm: maximal exact matches (suffix tree) + clustering, no
minimizer seeding, no chaining score.

| id | options | axis probed |
|---|---|---|
| nuc_c65   | `nucmer -c 65 -l 20` then `delta-filter -1`  | default-ish anchoring, 1-to-1 |
| nuc_c100  | `nucmer -c 100 -l 31` then `delta-filter -1` | stricter clustering |
| nuc_c65_m  | `nucmer -c 65 -l 20` then `delta-filter -m`  | many-to-many: keeps competing placements |

`delta-filter -1` (1-to-1) vs `-m` (many-to-many) is the MUMmer analogue of the
primary/secondary distinction and is the only way to see ambiguity in this family.

## Family C — external arbiters (not computed by us)

| id | provenance | what it gives |
|---|---|---|
| winnowmap | HPRC-shipped BAM, `winnowmap 2.03 -a -x asm5 --cs -t8 -r2k -W repetitive_k19.txt` | independent minimizer-weighted placement; emits s1/s2/de like minimap2 |
| cactus    | HPRC-shipped `minigraph-cactus` chain vs CHM13 | independent graph-based placement; interval coverage only, no score |

These were produced by another group with different code. Where our sweep says CONFIDENT and
these disagree, that is a finding, not a bug to fix.

**Haplotype convention VERIFIED from the BAM `@PG` CL line, not assumed:**
`hap1 = NA19240_pat`, `hap2 = NA19240_mat`. (The brief's note said the same; we confirmed it.)

## Two alignment geometries (both needed — they measure different things)

Measured cost: one whole-genome minimap2 run is ~970 s wall / 24 GB peak RSS on 9 threads.
The full 9x2 grid would be ~5 h of pure alignment, so the budget is allocated by what each
geometry can actually measure:

**Geometry 1 — whole-contig (assembly contigs as query, CHM13 as target).**
Measures colinearity, contig-shattering, breakpoint stability, coverage. This is the
geometry in which "the contig shatters" is even definable.
*Caveat discovered by inspection, not assumed:* minimap2 emits **one `s2` per query chain**,
so a 240 Mb contig reports a single `s2` shared by all its blocks (verified: `s2:i:293915`
repeated across consecutive blocks of the chr1 contig). Contig-level `s2/s1` is therefore
**not** the per-locus ambiguity signal Prototype 1 validated, and is recorded as
`s2s1_contig` and explicitly NOT used as the ambiguity axis.

**Geometry 2 — chunked (CHM13 10 kb windows as query, assembly as target).**
Each window is its own query, so `s1`/`s2` are that window's own primary and best-competing
chain scores. This is the geometry that yields a true per-locus `s2/s1`, and it is the one
used for the ambiguity axis in the trichotomy.

## Allocation actually run

| arm | settings | haplotypes | purpose |
|---|---|---|---|
| whole-contig presets | asm5, asm10, asm20 | mat + pat | structure + haplotype concordance |
| whole-contig params  | z2, z10, r5k, r1M, N50, asm20_z10 | mat | placement-stability axis |
| chunked              | asm10 `-N 50 -p 0.1` | mat + pat | per-locus s2/s1 ambiguity axis |
| MUMmer4              | 3 filter settings | mat, chromosome subset | cross-family (different algorithm) |
| winnowmap, cactus    | as shipped | mat + pat | external arbiters |

**Stated limitation, not hidden:** the 6 parameter-variant settings are run on the maternal
haplotype only. Placement-stability is therefore a mat-only statistic; the haplotype
concordance analysis uses the 3 presets, which were run on both. MUMmer4 is run on a
chromosome subset because whole-genome nucmer at this scale is not affordable in this
budget; the subset is named and the restriction is reported with every MUMmer number.

## Runtime
Recorded per setting to `out/sweep_runtime.tsv` (wall seconds, exit code, PAF line count).
