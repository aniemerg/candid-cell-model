# Human protein hormones and candidate receptors

Start with the **37 directed gene pairs** that two human catalogs list but that lack a joint event in the local [Reactome participant index](participants.md). Another 134 pairs meet only through alternatives. Of the 213 distinct pairs across these two catalogs' overlap, 42 have at least one joint event through direct or component paths.

```sh
python3 scripts/human_work.py ligands-evidence n_shared_events=0 n_possible_only_events=0 --limit 50
python3 scripts/human_work.py ligands record_id=Liu2024-S1-62
python3 scripts/human_work.py ligands-components record_id=Liu2024-S1-62
python3 scripts/human_work.py ligands-products accession=P41159
python3 scripts/human_work.py modifications-evidence work_id=P41159.222.2
```

For example, both sources list **LEP → LEPR**. The hormone catalog gives white adipocytes as a classical source and several candidate target tissues. [Reviewed human leptin](https://www.uniprot.org/uniprotkb/P41159/entry) has a chain feature `PRO_0000017685` at residues 22–167. The two accessions P41159 and P48357 share no event here. The shared cell already has [leptin production](../../runs/contributions/l07_lep_pparg.py) and [LEPRb surface presentation and capture](../../runs/contributions/l01_bbs_lepr.py). The absence of a shared event in one index cannot establish a model gap. A quantitative connection still needs evidence for secretion, extracellular availability, receptor binding and signaling in that context.

## Reading the tables

* [Hormones](ligands.tsv.gz) has 92 protein rows in 71 numbered groups. `Liu2024-S1-62` means row 62 of the pinned Supplementary Data 1. The record ID is local. Ligand and receptor columns preserve the source direction, including unknowns. The status is `listed` for 89 records. CARTPT → GPR68 carries a confirmation caveat, row 31 lacks a ligand gene, and INSL6 or INSL4 lacks a receptor. `multisite_maturation` is the source flag for maturation at multiple sites. A negative flag leaves processing open. Tissue names and group references describe the source context. The DOIs can apply to a whole family.
* [Components](ligands-components.tsv.gz) has 349 slots for 102 ligand genes and 124 receptor genes. Read each side separately. The vertical bar separates options and `&` groups subunits within one option. The one-based position records order only. FSHB and CGA form one source group in row 37. Row 36 lists three ligand options and two receptor groups without assigning every combination. Group size counts listed members and gives no copy numbers. Exact approved HGNC symbols lead to versioned GENCODE genes by HGNC ID and reviewed human UniProtKB accessions by HGNC cross-reference. Multi-valued fields are independent. CALCA, for example, leads to two protein entries.
* [Pair evidence](ligands-evidence.tsv.gz) contains 222 matches across 84 records. It requires an existing directed gene pair from the second catalog, with each symbol on the corresponding side in the first. Several hormones share precursor genes. Deduplicate on `all_pairs_row` for pair counts. The second catalog marks 208 distinct pairs as literature supported and five as putative. `pair_source` and `pair_evidence` preserve its categories, and `pmid_manual` preserves only explicitly supplied IDs. `group_member` flags ligand alternatives or a grouped subunit on either side. Even a `gene_pair` match leaves the active product and receptor form unresolved. Both sources can draw on the same literature.
* [Products](ligands-products.tsv.gz) links 103 ligand precursor accessions to 236 peptides, 69 chains and 94 propeptides. `precursor_records` lists records sharing the accession. Only 322 features have a product label. One additional P01024 feature falls outside the local [processing inventory](modifications.md). Use `work_id` there for coordinates, evidence and covalent links, or the UniProt feature ID for a product. Positions are one-based and inclusive with separate uncertainty modifiers. For example, INS has A and B chain features and a C peptide. A precursor match alone assigns no fragment to a receptor.

For each evidence pair, `shared_events` intersects events reached by exact reviewed accessions on both sides, through direct or component paths, in any role. `possible_only_events` adds the remaining overlaps requiring at least one alternative. Some alternatives may be mutually exclusive. Joint participation says nothing by itself about direct contact. A zero can reflect isoform IDs, missing roles, or the scope of the physiological event index. Check existing pathways and owners before adding a change.

## Sources, reuse and rebuild

* [Liu et al., 2024](https://doi.org/10.1038/s41467-024-46070-9), [Supplementary Data 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC10928088.1/41467_2024_46070_MOESM3_ESM.xlsx), sheet 1, rows with hormone type `protein`. The authors describe this supplement as a human signaling gene list. Taxon 9606 refers to that list. No mouse lemur expression measurements were transferred. This selection covers endogenous protein hormones and leaves other ligand classes open.
* [Ramilowski et al., 2015](https://doi.org/10.1038/ncomms8866), [Supplementary Data 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC4525178.1/ncomms8866-s3.xlsx), `All.Pairs`, columns B, D and N–P. The target species is human. A catalog entry does not establish that every underlying observation was made in humans or determine the sign of a response.
* Both supplements are adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include selection, flattening vertical merges, normalizing whitespace, shortening the CART label, extracting DOIs, indexing options, joining on symbols and counting overlaps. Additional sources are [HGNC, CC0 and UniProt Consortium, CC BY 4.0](functions.md), [GENCODE 50](genome.md), [reviewed UniProtKB 2026_04 processing features](modifications.md) and [Reactome 99, CC BY 4.0](participants.md).

From the repository root with Python 3.11 or newer, download the four files listed in [the SHA-256 manifest](ligands-sources.tsv). The [builder](../../scripts/human_ligands.py) checks their bytes and the uncompressed local HGNC, protein, modification and event participation tables. Live UniProt queries can advance to another release. Retain the matching responses when rebuilding this snapshot.

```sh
source_dir=$(mktemp -d)
tail -n +2 docs/human-work/ligands-sources.tsv | while read -r filename sha256 url
do
    curl -fsSL --retry 3 "$url" -o "$source_dir/$filename" || exit 1
done
python3 scripts/human_ligands.py "$source_dir"
```
