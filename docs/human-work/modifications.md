# Human protein processing, modifications and covalent links

Choose a feature type from the [class index](modifications-index.tsv) or an accession in the [per-protein counts](modifications-proteins.tsv.gz). The [feature table](modifications.tsv.gz) contains **129,525 annotations** on 20,302 reviewed human accessions. Its [evidence table](modifications-evidence.tsv.gz) has 156,764 records linked by `work_id`.

| Work to pick up | Feature rows |
| --- | ---: |
| Initiator methionine, signal and transit peptides, propeptides, chains and peptides | 28,430 |
| Modified residues, lipidation and glycosylation | 75,142 |
| Disulfide bonds and other cross-links | 25,917 |
| Non-standard residues, recorded separately from post-translational modifications | 36 |

## Picking a feature

For example, look up the processed chains and links for human insulin from the repository root.

```sh
gzip -dc docs/human-work/modifications.tsv.gz |
    awk -F '\t' 'NR == 1 || $2 == "P01308"'
gzip -dc docs/human-work/modifications-evidence.tsv.gz |
    awk -F '\t' 'NR == 1 || $1 ~ /^P01308\./'
```

- Keep `work_id` as a release-specific key. It combines accession, entry version and the one-based feature ordinal **before filtering** in this particular field selection. Order can change across releases. Preserve the UniProt `feature_id` when supplied, along with the sequence version and any explicit isoform accession. The 1,015 isoform-specific records use their own coordinate space. Blank `isoform` uses the displayed protein.
- `start1` and `end1` are one-based and inclusive, in amino acid residues. Read each endpoint with its modifier. `EXACT` specifies a position, `UNSURE` records uncertainty, `OUTSIDE` indicates an extent beyond the given boundary, and `UNKNOWN` leaves the value blank. **295 rows** have at least one non-exact endpoint. For a bond, the endpoints can represent linked residues. A single annotated site can be just one side of an interchain linkage. Never interpret the intervening residues as a modified span without checking the feature type.
- `annotation` preserves chemical labels, selected donor labels and selected processing or alternative-boundary notes. `qualifiers` records a limited set of words from the original description. Full product names, catalysts and free-text context are omitted. Recover product identities and remaining context by accession, feature ID or source ordinal. Alternative annotations can share a coordinate. An annotated chain need not imply cleavage, and multiple modifications need not coexist.
- Match evidence by key, preserving the ordinal within each feature. `eco` carries the [UniProt evidence code](https://www.uniprot.org/help/evidences). Interpret `reference` using `source`. A `Reference` number is local to the entry. A blank reference may be unspecified or withheld as marked by `reference_status`. The latter retains the evidence code but omits UniProtKB IDs outside the reviewed human set. Similarity, prediction and experimental support remain distinct. A zero `evidence_count` means no feature-level evidence tag was supplied.
- For a contribution, establish the relevant precursor, processed product, molecular partners, compartment and condition separately. A site annotation gives no measured occupancy, stoichiometry across molecules or reaction rate. Map any new form to the existing owner of the protein's abundance.

## Coverage

UniProtKB/Swiss-Prot **2026_04**, released 4 November 2026, returned exactly the 20,429 accessions in [proteins.tsv.gz](proteins.tsv.gz). One had no features in the 12 selected classes. The projection omits 1,023 of 130,548 source rows. It removes all selected features on 126 accessions and part of the annotations on 165 others. Every accession remains in the counts. No cell-type or expression filter is applied.

The [builder](../../scripts/human_modifications.py) conservatively screens primary protein labels and feature descriptions for explicit nonhuman or infection-related contexts and screens annotations for variants and interventions. This text filter can also omit native annotations with ambiguous wording. The inventory excludes sequence strings, variants, mutagenesis, binding sites, general comments and biological procedures. It covers [position-specific annotations](https://www.uniprot.org/help/sequence_annotation) within the selected release and scope. It cannot establish that a modification occurs in a particular living cell. Absence from the inventory is an evidence gap.

## Rebuild

With the matching [protein table](proteins.tsv.gz) present, use the following field projection. The public stream changes with UniProt releases. Preserve the response and release headers locally. The builder checks the decompressed response against the pinned SHA-256 and rejects changed inputs. A later release needs a new snapshot and accession reconciliation.

```sh
curl -fsSLG 'https://rest.uniprot.org/uniprotkb/stream' \
    --data-urlencode 'query=(organism_id:9606) AND (reviewed:true)' \
    --data-urlencode 'fields=accession,version,sequence_version,ft_init_met,ft_signal,ft_transit,ft_propep,ft_chain,ft_peptide,ft_non_std,ft_mod_res,ft_lipid,ft_carbohyd,ft_disulfid,ft_crosslnk' \
    --data-urlencode 'format=json' --data-urlencode 'compressed=true' \
    -D /tmp/uniprot-features.headers -o /tmp/uniprot-features.json.gz
python3 scripts/human_modifications.py /tmp/uniprot-features.json.gz
```

Adapted from [The UniProt Consortium](https://doi.org/10.1093/nar/gkag1225), UniProtKB/Swiss-Prot, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) per [UniProt's license](https://www.uniprot.org/help/license). Changes include field selection, conservative exclusions, tabulation of coordinates and evidence, label shortening and counts.
