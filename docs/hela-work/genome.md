# Genome and local chromatin work

[Genome inventory](genome.tsv) gives each of the 6,036 named [pulse cohorts](../../calibration/hela/unified/pulse/cohorts.csv.gz) a stable key such as `G.FOS`. Use a key or a range of keys to identify work in a branch or issue. Check the current mapping and implementation for that key before starting. One gene can have several initiation sites.

## Starting inventory

Rebuild with `python3 scripts/hela_genome_inventory.py` from the model root. Sources are the files at `e8d9a287f`. The script collapses repeated time points by gene and excludes five aggregate groups with blank accessions. It reads native transcript tables as literals. No cell run is involved.

| Filter on `source` | Genes | Starting point |
| --- | ---: | --- |
| `geometry` | 5,016 | [Representative geometry](../../runs/hela/transcript_geometry.tsv) gives 4,538 RefSeq and 478 GENCODE V29 transcripts. |
| `LOCI` | 952 | [Native RefSeq profiles](../../runs/transcript_parameters.py) include QTRT1 and QTRT2 even though their pulse templates say `direct`. |
| `EXTRA_LOCI` | 2 | [ACTB and ALDH2](../../runs/hela/nuclear_rna.py) use separate native profiles. |
| `unresolved` | 66 | A borrowed length bin supplies processing geometry. Find a defensible transcript identity before assigning that template a location. |

`accession` and `length_aa` identify the protein and its length in amino acids. `transcript` is the versioned representative or blank if unresolved. `template_geometry` preserves the saved pulse label. [Selection criteria and source hashes](../../runs/hela/geometry.py) describe the UCSC hg38 RefSeq Select and GENCODE snapshots. The 5,970 representative IDs do not establish which isoforms HeLa uses.

## Work a contributor can take

1. **Resolve a transcript.** For example, `G.KLF4` lacks a representative. Cross-reference the protein accession, coding length and a versioned human transcript on a named assembly. Retain conflicting candidates with the reason for ambiguity. Never replace a missing version with a different version silently.
2. **Add a start.** For a resolved transcript record chromosome, strand and interval. On 0-based half-open intervals the first transcribed base is `start` on the plus strand and `end - 1` on the minus strand. Keep distinct starts, and share a start across transcripts at the same locus, position and strand. Document the source release. A transcription start alone supplies no regulatory activity, occupancy or HeLa copy number.
3. **Connect a site.** Link independent promoter evidence to the start and distinguish the studied cell type. Give available DNA, accessible sites and occupied sites explicit units and owners. Supply the opening, closing, binding, release and initiation rules with named unknowns. A repaired locus should recover access via the same local state. Keep HeLa dosage evidence separate from human reference coordinates.
4. **Route initiation once.** Combine supported inputs before [the shared transcription request](../../runs/hela/unified.py). Keep alternative starts from multiplying baseline output. Respect `rna_owner` when handing off to [nuclear RNA processing](../../runs/hela/nuclear_rna.py) or [the QTRT path](../../runs/hela/cell.py). Reuse existing delivery and loss.

This inventory records the starting scope. Count mapped loci, connected mechanisms and [demonstrated behavior](../hela-goals.md) separately.
