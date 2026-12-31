# Human genes and transcript starts

Pick a full `gene_id` in the [gene table](genes.tsv.gz), follow it into the [transcript table](transcripts.tsv.gz), and cite the relevant `transcript_id` or `start_id` in a contribution. Use the [biotype counts](genome-biotypes.tsv) to choose a class of work. Gene symbols recur at multiple loci.

[GENCODE human release 50](https://www.gencodegenes.org/human/release_50.html) supplies the comprehensive primary assembly annotation for GRCh38.p14 (Ensembl 116). The inventory retains every gene and transcript record, including noncoding RNAs, pseudogenes, provisional annotations and the `artifact` biotype. It covers chromosomes, including 37 mitochondrial genes, and primary scaffolds with 208 more genes. Assembly patches, alternate haplotypes and separate prediction tracks lie outside this release's PRI file. No expression or cell-line filter was applied.

| Inventory | Count |
| --- | ---: |
| Versioned gene IDs across 38 gene types | 78,941 |
| Versioned transcript IDs across 44 transcript types | 646,577 |
| Genes with multiple annotated 5′ positions | 34,701 |
| Distinct gene and start pairs | 390,364 |
| Distinct strand-specific 5′ positions | 389,722 |

## Choosing a task

For example, CCND1 gene `ENSG00000110092.6` has 12 annotated transcripts at seven starts. List those candidates from the repository root with

```sh
gzip -dc docs/human-work/transcripts.tsv.gz | awk -F '\t' 'NR == 1 || $4 == "ENSG00000110092.6"'
```

A contributor could identify which of these starts has matching stranded 5′ evidence in a named cell type, link the supported element to a chromatin and occupancy rule, then route initiation once to the relevant transcripts. Keep the other starts in scope. Distinguish alternative transcripts that share a start from separate sites. Establish copy state, cell-specific use and kinetics independently. This inventory assigns no regulatory activity or demonstrated model behavior.

## Reading the columns

- `gene_id` and `transcript_id` preserve the full [GENCODE identifiers](https://www.gencodegenes.org/pages/data_format.html). Stable IDs and versions are also separate columns. `symbol` is the source gene name. Optional HGNC and protein identifiers are blank when omitted by GENCODE. A protein ID alone leaves translation and protein abundance unresolved.
- `chrom` preserves the reference sequence label. `[start0, end0)` is a zero-based half-open span in bp. On the plus strand the first annotated base is `start0`. On the minus strand it is `end0 - 1`. `span_5p0` marks the gene boundary. `tss0` marks each annotated transcript boundary. `start_id` combines assembly, sequence label, strand and `tss0`. A shared coordinate can occur under multiple genes.
- `n_transcripts` counts transcript records for a gene. `n_starts` counts distinct `start_id` values within it. The [mRNA_start_NF tag](https://www.gencodegenes.org/pages/tags.html) marks an unconfirmed RNA start on 14,313 records. A zero means the tag is absent. All boundaries remain candidates. A processed RNA or mitochondrial feature can begin within a longer precursor.

## Rebuild

The [standard-library script](../../scripts/human_genome.py) takes a local copy of the [open annotation](https://www.gencodegenes.org/pages/data_access). The GTF header is dated 2026-04-08. The compressed input matches the [published MD5](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/MD5SUMS) `289b91e5e95e8b0450d223246f10a12e`. The script pins SHA-256 `89bbad69a8c89fee5fadec0a2f14a098752d27a4ef7f24e4de9bac681e1b18f4`, preserves source order and omits local names and timestamps from gzip headers.

```sh
source_dir=$(mktemp -d)
filename=gencode.v50.primary_assembly.annotation.gtf.gz
curl -fsSL "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/$filename" -o "$source_dir/$filename"
python3 scripts/human_genome.py "$source_dir/$filename"
```
