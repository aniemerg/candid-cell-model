"""R-HSA-6810238. SNAPc at the proximal element starts Pol II snRNA genes.

Kuhlman 1999 (PMID 10022900, purified factors, human U1 promoter)
reports that the proximal sequence element is recognized by SNAPc
and is sufficient for basal transcription in vitro, that SNAPc is
not needed at mRNA-type promoters and is thought to recruit TBP,
and that TFIIA, TFIIB, TFIIF and TFIIE are required for efficient
Pol II transcription from snRNA promoters. Gunderson 1990 (PMID
2125285, HeLa extract) has the U1 promoter initiating correctly at
+1 and responding to its distal and proximal elements. Zaborowska
2012 (PMID 22441827, human cells) finds a TBP and TAF subset on
these genes that differs from protein-coding genes. No rate,
affinity or occupancy is taken.

l04_snrna_dse let a U1 or U2 gene template as soon as Oct-1, Sp1
and ZNF143 filled its distal element, with SNAPc absorbed in the
weight. Resolve that step. A distal-occupied gene must now load one
competent SNAPc of l04_snapc5 at its proximal element, and only the
loaded gene takes the Pol II completion share and writes capped
extended snRNA for Integrator. The two templates moved here from
l04_snrna_dse, so each gene still has one source of its snRNA.

This joins two polymerase systems on one factor. The same SNAPc
pool loads U6 promoters for Pol III and is read at RPPH1 and BRF2
sites. U1 and U2 genes now compete with those for it, and each
loaded gene withholds one SNAPc from them. At the 1 U standing
SNAPc and 0.001 U gene cohorts SNAPc is in excess and the distal
factors stay limiting. Lower SNAPc toward the gene scale and it
takes over, for Pol II and Pol III snRNA genes together.

Assumed. SNAPc loads only on distal-occupied genes, which absorbs
the basal PSE-only activity seen in vitro. The distal factors
cannot leave while SNAPc is loaded. Loading borrows the 1/(U T)
and 2 T residence that l04_snapc5 uses at U6. TBP, the TAF subset
and the four general factors are required but are not charged per
gene: they stay absorbed in the shared productive Pol II share.
Free TFIIB and RAP30 exist as optional pools tied to another
scaffold and are not drawn here. U4, U4atac, U5, U11 and U12 genes
are not resolved, unknown and not zero.

Still silent by default, since Oct-1 and ZNF143 start at zero.
With them supplied, vary SNAPc and compare extended U1 and U2 with
early U6. Count one SNAPc and one of each distal factor per loaded
gene. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l04_ints11 as cut, l04_snrna_dse as dse, transcription as tx
from runs.contributions.l04_snapc5 import snap
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class PseLoading(NucleosomeContact):
    source = (
        "PMID 10022900: SNAPc recognizes the PSE. One SNAPc per gene. "
        "Borrow the l04_snapc5 U6 loading scale, 1/(U T) with 2 T residence."
    )


class LoadedSnrnaTemplate(dse.SnrnaTemplate):
    source = (
        "PMID 10022900, 2125285, direction only. SNAPc-loaded, "
        "distal-occupied genes take the small Pol II completion share "
        "of l04_mnt. The general factors are absorbed in that share."
    )


genes = (("u1", dse.u1_bound, cut.u1), ("u2", dse.u2_bound, cut.u2))
loaded = {label: cell.stock(nucleus, label + "_dse_pse_snapc", U) for label, _, _ in genes}
# SNAPc has its one policy in l06_rpph1. Each distal-occupied gene has
# its policy in l04_snrna_dse. Each loaded gene is drawn only by its
# own release.
parts: tuple[Component, ...] = tuple(
    part for label, occupied, product in genes for part in (
        PseLoading(reader=snap, free=occupied, bound=loaded[label]).named(f"l07b_{label}_pse_snapc"),
        LoadedSnrnaTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                            available=loaded[label], message=product).named(f"l07b_{label}_pse_template"),
    )
)
start: dict[Stock, Quantity] = {s: 0 * U for s in loaded.values()}
