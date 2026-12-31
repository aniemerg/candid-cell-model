# Find an existing contribution for a protein

Start with a reviewed human accession in [the navigation table](owners.tsv.gz). Follow its files to the stock declaration, synthesis, turnover and consumers. These are search results from the published `human-work` snapshot at `350f0b5c8a7219ca4ab31ee8848848b6e2409981`. A reference can mean an analogy, a shared substrate, a different molecular form or merely a name collision. Read the source before assigning responsibility for any process.

## Follow one protein

For example, `O60488` identifies ACSL4. [The arachidonate contribution](../../runs/contributions/l06_acsl4.py#L27) declares `active_acsl4` and `acsl4_unloaded`. [Ligand exchange](../../runs/contributions/bl_cof_acsl4.py#L14) imports these stocks. [Another activation route](../../runs/contributions/l05_acsl4_epa.py#L7) imports `active` from that same module. An additional substrate could therefore involve several consumers of a shared enzyme. Check the current code for changes since the snapshot.

Run the searches below from the repository root.

```sh
python3 scripts/human_work.py owners accession=O60488
python3 scripts/human_work.py owners-files accession=O60488 --limit 0
python3 scripts/human_work.py owners-imports from_path=runs/contributions/l06_acsl4.py
python3 scripts/human_work.py owners-gem accession=O60488
```

- **[Navigation](owners.tsv.gz)** has one row for every accession in [proteins.tsv.gz](proteins.tsv.gz). Filenames are relative to [runs/contributions](../../runs/contributions/). A colon before a number gives a one-based source line. Pipes separate alternatives. The `gem` column lists Ensembl gene IDs. If `lookup` is `unresolved`, search the [aliases, previous symbols](hgnc.tsv.gz), processed products, partners, pathway identifiers and other source directories. An empty search leaves implementation status open.
- **[Candidate files](owners-files.tsv.gz)** retains every matching file for each accession. The `clue` selects one starting point per file, in the order below. Other columns keep concurrent matches. For example, `ACSL4@20` marks the first occurrence of that symbol at line 20. Files beginning with an underscore are listed separately as `set_aside` following the [contribution loader](../../runs/contributions/__init__.py). No file was loaded to establish activity.
- **[Import links](owners-imports.tsv.gz)** gives the named imports in direct `from runs.contributions.module import ...` statements, including aliases. Filter on `path` for dependencies or `from_path` for possible consumers. Inspect the imported names to see which quantities are actually shared. This search misses dynamic imports and indirect access.
- **[Metabolic links](owners-gem.tsv.gz)** separates an exact identifier in the upstream [Human-GEM mapping](../../calibration/hela/human_gem/genome_data/genes/mapping.csv) (`in_upstream`) from a local assignment (`assigned`). `mapping_line` and `stock_line` count from line 1 including the CSV header. An exact assigned row has `match=uniprot_exact` and a [stock table](../../calibration/hela/human_gem/genome_data/genes/stocks.csv) line. A proxy or unresolved identifier deserves separate work. For example, MOCS2 maps to both O96007 and O96033. A match supplies no cell-independent abundance or catalytic activity.

## Read the clues

| Clue | What the source contains |
| --- | --- |
| `stock_and_text` | A stock-like key and its exact gene symbol or protein accession somewhere in the file |
| `helper` | An exact gene symbol as a positional string in a recognized helper call. Brackets mark the one-based argument number |
| `accession_text` | An exact accession token, possibly in a comment or citation |
| `symbol_text` | An exact gene token, possibly a short abbreviation or part of a compound name |
| `stock_name` | A stock-like key without a matching symbol or accession reference |
| `filename` | A matching name component in the file stem |

Symbols come from UniProt primary names and approved HGNC symbols linked directly by accession. Multiple names per accession and multiple accessions per symbol are preserved. `other_accessions` lists alternatives sharing the matched labels. The textual search is case-sensitive and includes comments and string literals. It keeps known punctuated symbols intact and otherwise treats hyphens and slashes as separators, so a reference may concern only one isoform.

The static search recognizes `stock` and `golgi_stock` calls, literal string lists in comprehensions and fixed fragments of some generated keys. A question mark represents unresolved code. The search matches complete underscore-separated key components using lowercase symbols with punctuation removed or replaced by underscores. Such matches can be coincidental. The [builder](../../scripts/human_owners.py) lists recognized helpers. Other wrappers, runtime names, assemblies and aliases can conceal a connection. These files establish no mechanism, expression level, run result or completion status.

## Rebuild

Run `python3 scripts/human_owners.py` in a Git checkout containing the pinned public commit, or pass `--repository /path/to/checkout`. The builder reads committed blobs only, parses Python as text and syntax trees, and writes the four tables beside this guide. Line references refer to that commit. The working tree and later commits do not supply inputs.

Protein and gene identifiers come from the [public identity tables](functions.md), including [UniProtKB under CC BY 4.0](https://www.uniprot.org/help/license) and [HGNC](https://www.genenames.org/). The metabolic links reformat the [public mapping and its evidence labels](../../calibration/hela/human_gem/genome_data/genes/README.md) derived from Human-GEM v2.2.0, SysBioChalmers, [CC BY 4.0](../../calibration/hela/human_gem/genome_data/LICENSE.md).
