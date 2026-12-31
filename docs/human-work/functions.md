# Molecular identities, functions and cellular locations

[45,633 HGNC records](hgnc.tsv.gz) preserve aliases and previous names. Of these, 41,741 match a GENCODE 50 locus by HGNC ID and 42,852 match by Ensembl ID. The last two columns keep these routes separate with pipe-delimited versioned genes.

[20,429 reviewed human UniProtKB accessions](proteins.tsv.gz) include the 20,414 in [the progress denominator](../../data/human_proteins.tsv) plus 15 others. Thirteen additional records lack a primary gene symbol. Two use TRA and TRB. Length is in amino acids. The last two columns report HGNC matches by accession and GENCODE gene matches by UniProt's own HGNC IDs. Of 20,103 accessions with the latter match, 148 have multiple loci. Check aliases, processed products and complexes before adding a stock.

## Find evidence

Choose a [GO category](go-index.tsv). Follow the reference behind an assertion to establish the molecular form, tissue, stage and direction of action.

```sh
python3 scripts/human_work.py go-terms 'name=DNA replication'
python3 scripts/human_work.py go-protein term=GO:0006260 --select accession,symbol,relation,evidence,reference
python3 scripts/human_work.py hgnc symbol=INS
python3 scripts/human_work.py proteins accession=P01308
```

[The ontology](go-terms.tsv.gz) includes 38,092 non-obsolete terms across species. Of these, 11,148 biological processes, 4,902 molecular functions and 1,974 cellular components have a positive direct human annotation in these files. Absence can reflect incomplete curation, differences between releases or biology specific to another species.

[The four files](go-sources.tsv) index [proteins](go-protein.tsv.gz), [isoforms](go-isoform.tsv.gz), [complexes](go-complex.tsv.gz) and [RNAs](go-rna.tsv.gz). Source group and original one-based line number identify an assertion. Distinct subjects count database, accession and form together. Keep accession, form, relation, extension, interacting taxon and date. The GAF name and synonym fields are omitted. NOT negates a specific assertion. ND records a lack of data. Positive counts exclude both. Electronic annotations (IEA) are a subset of positive assertions in the term counts. Multiple lines may draw on the same study. None of these counts measures activity, abundance or rates.

The ontology predates the GOA release. [27 unresolved term IDs](go-unplaced.tsv) retain their 202 assertions with a blank resolved term. The index resolves alternate IDs and uses only is_a and part_of ancestors to organize work under the generic GO slim. Groups overlap. Counts of directly annotated terms use no propagation. See the [GAF specification](https://geneontology.org/docs/go-annotation-file-gaf-format-2.2/).

## Rebuild and attribution

Build [genes](genome.md) first. Save these files in one directory and run `python3 scripts/human_functions.py DIRECTORY`. The [builder](../../scripts/human_functions.py) pins SHA-256 values, using uncompressed bytes for UniProt. Live URLs can advance. Retrieve the corresponding release or deliberately update the pins and recount if the files differ.

* [HGNC complete set](https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt), modified 18 December 2026, as hgnc_complete_set.txt. [HGNC, CC0](https://www.genenames.org/about/faq/).
* [UniProtKB 2026_04 reviewed human entries](https://rest.uniprot.org/uniprotkb/stream?format=tsv&compressed=true&fields=accession,id,gene_primary,gene_synonym,protein_name,length,protein_existence,xref_hgnc,xref_ensembl&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29) as proteins.tsv.gz. [UniProt Consortium, CC BY 4.0](https://www.uniprot.org/help/license).
* [Gene Ontology Consortium](https://geneontology.org/docs/go-citation-policy/), [go-basic.obo](https://current.geneontology.org/ontology/go-basic.obo), release 2026-07-26, CC BY 4.0.
* [EMBL-EBI GOA human GAF 2.2](https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/), generated 2 December 2026. Obtain goa_human.gaf.gz and the three sibling files ending in _isoform.gaf.gz, _complex.gaf.gz and _rna.gaf.gz. See the [source README](https://ftp.ebi.ac.uk/pub/databases/GO/goa/HUMAN/README).

> GOA - GO Annotation
> Copyright 2018 (C) The European Bioinformatics Institute.
> This README and the accompanying databases may be copied and
> redistributed freely, without advance permission, provided that this
> copyright statement is reproduced with each copy.
