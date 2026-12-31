# Look up one gene offline

From the repository root, use the [gene lookup](../../scripts/human_gene.py) with an exact GENCODE 50 symbol, a stable or versioned Ensembl gene ID, or a reviewed UniProt accession. It reads the checked-in tables with Python 3.10 or newer. No installation or network connection is needed.

```sh
python3 scripts/human_gene.py GCK --cage Hepatocyte --cage "pancreas, adult"
python3 scripts/human_gene.py INS --hormones 4
python3 scripts/human_gene.py ENSG00000106633 --sites 4
python3 scripts/human_gene.py ENSG00000106633.18 --top 5
python3 scripts/human_gene.py P35557 --files 6
```

The search is case-sensitive. It preserves all exact locus matches and all linked accessions. A protein lookup follows the existing HGNC mapping and also shows other products linked to the same locus. If no locus matches that accession, the protein record remains visible. Use [HGNC](hgnc.tsv.gz) to investigate aliases separately. Limits affect examples only. Set any limit to zero to hide that list.

## Read a result

- **RNA paths and starts.** The [gene index](genes-work.tsv.gz) links to [junctions](junctions.md) and [stranded starts](sites.md). Start counts overlap. By default two examples show their zero-based position and one transcript each. Exact FANTOM5 representative bases come first, then other same-strand peak overlaps. SCREEN overlaps break ties before genomic order from 5′ to 3′. SCREEN elements are unstranded. For GCK, six transcripts share the start at chr7 position 44,189,438 on the minus strand.
- **CAGE by sample.** Use an exact sample label, library ID or [CL or UBERON term](cell-links.md). Repeat `--cage` to see [raw counts for named libraries](cage-counts.md). This prints all peaks crossing a same-strand start at the locus, even when `--sites` hides the individual transcripts. One peak can contain more than one start.
- **Regulation.** Unique and ambiguous counts refer to how the selected endpoint maps to loci. The other endpoint and [reported direction](regulation.md) can still be unresolved.
- **HPA 25.1 RNA.** The three highest positive [cell-type summaries](expression.md) are displayed in nCPM, with ties sorted by label. A zero was reported at the source precision. A blank has no source value. No linked profile means the locus lacks an expression row. These values cannot assign an isoform or determine protein abundance.
- **HPA 25.1 protein.** Qualitative [staining annotations](protein-context.md) belong to specific tissue and cell labels. No named context, no linked record and an explicit “Not detected” call have different meanings. The source labels differ from the RNA summaries.
- **Hormones.** When the locus is a [candidate hormone or receptor component](ligands.md), the source row and side identify the record. Check the full set of required partners and alternatives, the mature product and the status before choosing a mechanism.
- **Protein and source leads.** The [protein index](proteins-work.tsv.gz) separates direct or component [Reactome](reactome.md) links from possible-only links, and curated assemblies from predictions. [Feature counts](modifications.md) include processing. By default two [candidate files](owners.md) appear per protein. Inspect the named source and check the Human-GEM assignment before adding a mechanism.

For all GCK starts or all file references, follow the displayed keys into the underlying tables.

```sh
python3 scripts/human_work.py sites gene_id=ENSG00000106633.18 --limit 0
python3 scripts/human_work.py owners-files accession=P35557 --limit 0
```
