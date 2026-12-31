# Human transcriptional regulation

Choose a regulator from the [CollecTRI2 index](regulation_collectri2_index.tsv) or [TRRUST index](regulation_trrust_index.tsv). Each index counts distinct targets by the directions **reported in its own source**. Both include every regulator regardless of cell type, activity, protein production or successful gene mapping. Use the case-sensitive `pair_id` (regulator followed by a colon and target) to pick up work across sources. For example, inspect `TP53:MIR34A` for conflicting evidence on a regulatory RNA target.

| Source | Regulators | Targets | Pairs | Activation only | Repression only | Both | Unresolved | Absent |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [CollecTRI2 v1](regulation_collectri2.tsv.gz) | 3,253 | 13,211 | 230,408 | 102,213 | 51,629 | 29,313 | 47,169 | 84 |
| [TRRUST v2 human](regulation_trrust.tsv.gz) | 795 | 2,492 | 8,427 | 2,937 | 1,715 | 207 | 3,568 | 0 |

There are **230,518 distinct pairs** across 3,267 regulator and 13,243 target labels. The tables share 8,317 exact pairs. CollecTRI2 already incorporates TRRUST evidence. Count independent studies only after matching references. These are leads for mechanisms across biological contexts. A reported direction alone establishes neither direct binding, site location, cell specificity nor simultaneous activity. Some evidence comes from other species.

## Find and extend a pair

The [combined locus lookup](pairs.tsv.gz) keeps all 230,518 pairs. Use `python3 scripts/human_work.py pairs target=INS` to find both source summaries, their row counts, separate ExTRI2 and TRRUST reference lists and every exact [gene](genome.md) match. Follow a unique target into the [start table](sites.md) by versioned ID. Direction and reference lists are independent sorted sets. Recover individual claims from the source tables. A missing source leaves a blank list, while a reported conflict remains visible. This derivative table adds exact symbol joins and is shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) with source credits below. Rebuild with `python3 scripts/human_pairs.py docs/human-work` after building the regulatory and gene inventories.

From the repository root, select one regulator across both data products with this command.

```sh
for name in collectri2 trrust
do
    gzip -dc "docs/human-work/regulation_${name}.tsv.gz" |
        awk -F '\t' 'NR == 1 || $2 == "TP53"'
done
```

1. Retain both original labels. Join each to `symbol` in [GENCODE 50](genes.tsv.gz) and inspect all matches before assigning a locus or transcript. This exact join yields one gene per endpoint for 227,178 pairs. Another 3,104 lack at least one match and 236 match multiple loci with neither endpoint missing. Family labels such as `NFKB` need composition evidence before assigning subunits. Neither source specifies complex stoichiometry. Keep RNA loci such as `H19`, `XIST` and `MIR34A` distinct from mature products. Unique matches include 426 miRNA and 351 lncRNA target labels.
2. Compare original references and conditions for the pair. `both` records explicit directions in both senses, potentially in different systems. `unresolved` has a record without an explicit direction. `absent` has a published regulome weight but no exact aggregate row. A single direction can coexist with unknown observations. Check the original experiment even when the sources agree.
3. Record the regulator form and partners, biological condition, active or inactive state, and transcript or regulatory element when supported. Establish a direct interaction independently of direction. Reuse the existing expression owner and distinguish one mechanism reported repeatedly from distinct conditional mechanisms. These tables describe evidence available for future work.

## Read the evidence

**CollecTRI2** has one row per regulome pair. `regulome_id`, `weight`, `tf_type` and `auto_regulation` preserve the published values, including blanks. The 160,046 positive and 70,362 negative weights are direction labels. `direction` is computed separately from the aggregate evidence. Of the 153,842 pairs with one explicit direction, 99 oppose the weight, including `PAX6:EPHB1`. `weight_alignment` marks these as `opposes`, matching directions as `agrees`, and otherwise repeats `unresolved`, `both` or `absent`.

- `positive_sources` and `negative_sources` list components by explicit sign. `+_-` contributes to both. `unknown_sources` records explicit unknown, question mark and not-applicable labels. `unsigned_sources` records empty sign slots or a component with no sign field. Semicolons separate sources. A component can occur in several columns. These are presence indicators, without voting or confidence weighting.
- `extri_refs` and `extri_signs` are parallel pipe-separated vectors in original order, including repeats, unknowns and PMC identifiers. `extri_tf_type` records the aggregate annotation. Preserve distinct reference types until article identities are resolved.
- `aggregate_line` points to the one-based physical line in the decompressed, pinned `CollecTRI2.tsv.gz`, counting metadata and header. Recover all original component references, species, assay and confidence fields there. For example, line 3 contains `CHCHD2:GNPTG`. The 84 missing rows have an empty pointer.

**TRRUST** preserves all 9,396 observations. Use `source_line` for the original one-based row, `regulation` for its reported sign and `references` for its original semicolon-separated identifiers. Resolve nonnumeric entries such as `1724219e` from the literature. The pair-level `direction` repeats across observations. The counts here follow the exact labels in the pinned human download, which differ from the published overview totals.

## Rebuild and attribution

Place these three inputs in one directory and run `python3 scripts/human_regulation.py DIRECTORY`. The [builder](../../scripts/human_regulation.py) checks their SHA-256 hashes, joins exact labels and writes the two tables and two indexes. It uses only the Python standard library.

- [CollecTRI2 dataset and regulome, v1](https://doi.org/10.5281/zenodo.19773408), Núria Fabrega, Liv Thommesen, Alfonso Valencia, Astrid Lægreid and Miguel Vazquez, 25 April 2026. Download [CollecTRI2.tsv.gz](https://zenodo.org/records/19773408/files/CollecTRI2.tsv.gz) and [CollecTRI2_regulome.tsv.gz](https://zenodo.org/records/19773408/files/CollecTRI2_regulome.tsv.gz). The selected fields, sign summaries and index in `regulation_collectri2*` derive from this release under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- [TRRUST v2](https://doi.org/10.1093/nar/gkx1013), Heonjong Han and colleagues. Download [trrust_rawdata.human.tsv](https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv), file dated 16 April 2018. The annotated rows and index in `regulation_trrust*` are distributed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) per the [database terms](https://www.grnpedia.org/trrust/).
