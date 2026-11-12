# Design card: latticemap (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.526 | 0.556 |
| strobealign | 0.552 | 0.694 |
| minimap2 | 0.482 | 0.556 |
| snap-aligner | 0.650 | 0.611 |
| bwa-mem2 | 0.280 | 0.361 |
| lra | 0.479 | 0.389 |
| nextgenmap | 0.734 | 0.694 |
| dragmap | 0.443 | 0.528 |
| ngmlr | 0.708 | 0.694 |
| bowtie2 | 0.282 | 0.306 |

strobealign, nextgenmap and ngmlr explain the largest share of this tool's components alone (0.694).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 4 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.286.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| candidate_selection | Short-read candidates are ranked by seed votes, truncated, and only a fixed top subset plus mate-admitted candidates receives edit scoring. | no family/method fits: prioritised_extension_order requires stopping when further candidates cannot improve the result, whereas this is a fixed support-ranked evaluation budget with no such stopping test; relative_score_cutoff requires a fraction of the best score, which is absent. The budget values themselves are not mapped. |
| candidate_selection | The long-read branch suppresses candidate starts near higher-ranked retained starts within the same contig and orientation. | no family/method fits: the ontology has no candidate-locus proximity suppression method; diagonal_clustering groups hits, while this later choice discards already formed candidates. It is neither relative-score filtering nor overlap-based primary marking of aligned read spans. |
| alignment_selection | The mapper reports one best placement, using minimum edit-and-vote cost for independent short reads and maximum seed-group rank for long reads; short-read equal costs keep the first encountered best and long-read vote sorts specify no tie-breaker. | no family/method fits: multi_mapping_policy lists overlap-based primary marking, read-seeded random tie-breaking and all-hits reporting, but not deterministic first-best or best-only selection. No listed method can be used with unlisted because the mismatch is at method level. |
| mapping_quality | Long-read MAPQ combines the margin between the two best sufficiently separated diagonal-group ranks with query-seed-span coverage adjustments, without base-level alignment or ordered chains. | no family/method fits: score_margin requires alignment scores, while these are seed-group ranks; chain_margin and chain_score_ratio_with_anchor_count require chain scores and an anchor-count-dependent chain formula, but no chains or chain-score ratio are computed. This is not a posterior or learned predictor. |

Slots in which the mapping found no component: split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 231 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
