# Design card: helixweave (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.441 | 0.329 |
| famsa | 0.550 | 0.463 |
| mafft | 0.685 | 0.704 |
| clustalo | 0.435 | 0.385 |
| kalign | 0.394 | 0.298 |

mafft explains the largest share of this tool's components alone (0.704).

## Outside the library

RUS is 0.146: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.146; counting them as unexplained gives 0.233.

The reference tools score 0.083 to 0.357 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.146, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| guide_tree | `guide_tree/agglomerative_clustering/neighbour_joining/unlisted` | published_in_field | MUSCLE implements neighbour joining beside UPGMA and prefers UPGMA because it scored slightly better (Edgar 2004); the method is from Saitou and Nei (1987). | proalign.cpp:557-557; proalign.cpp:561-561; proalign.cpp:702-706 |
| guide_tree | `guide_tree/topology_without_distances/chained_tree/unlisted` | published_in_field | Boyce et al. show that simple chained guide trees, even with random sequence order, give accurate alignments for families with many sequences. | proalign.cpp:579-579; proalign.cpp:585-585; proalign.cpp:587-587; proalign.cpp:590-590; proalign.cpp:692-692 |
| assembly_strategy | `assembly_strategy/alignment_combination/alignment_consensus/unlisted` | published_in_field | M-Coffee combines the output of several aligners into one alignment with T-Coffee consistency (Wallace 2006, abstract); MergeAlign builds a consensus from independent alignments (Collingridge 2012, abstract). | proalign.cpp:368-368; proalign.cpp:369-369; proalign.cpp:370-370; proalign.cpp:702-706; proalign.cpp:706-706 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| pairwise_distance | Guide-tree distances include one minus cosine similarity between square-root reduced-alphabet word-count vectors, used alone when the library is disabled and blended with alignment-derived distance otherwise. | The word_matching family fits, but its only method requires a fraction of shared k-mers; a normalized dot product of square-root counts is not literally that fraction. The embedding family offers only distances to seed sequences, which are not used. No listed method fits, so reduced_alphabet or a method-level unlisted variant would conceal a method mismatch. |
| gap_model | Each profile-column match incurs an additional charge proportional to weighted residue-gap occupancy across the two columns, separate from gap-state opening and extension costs. | This is a gap charge for existing residue-gap pairs in columns being matched, so gap_model is its role. No listed method covers this occupancy-product charge: it neither opens or extends a DP gap run nor modifies opening or closing penalties, and it is not an evolutionary or probabilistic gap model. |

Slots in which the mapping found no component: auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 141 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
