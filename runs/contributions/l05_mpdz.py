"""O75970 MPDZ (MUPP1). A second L27 scaffold competing with PATJ
for PALS1 at the apical junction.

Roh et al., J Cell Biol 2002 (mammalian epithelial cells) show that
PALS1 binds both PATJ and MUPP1 through L27 pairing. Adachi et al.,
Mol Cell Biol 2009 (epithelial cells) find the two paralogs share
PALS1, claudin and JAM partners, while only PATJ is needed for
junction formation. GO:0016327 places MPDZ at the apicolateral
membrane (IDA, PMID 15364909). The cell already builds
CRB3A:PALS1:PATJ in l06_crb3.

Limiting site: the single PALS1 L27 site on each CRB3A:PALS1 pair.
MUPP1 occupying it gives an alternative trimer that lacks PATJ, so
fewer pairs go on to PATJ, p114RhoGEF docking in l02_patj_gef and
ZO-3 bridging. At fixed CRB3A and PALS1 vary MUPP1 and compare PATJ
trimers and ARHGEF18 arrival. Count one CRB3A, one PALS1 and one
MUPP1 in the alternative trimer. Free plus bound MUPP1 and its loss
are conserved. Pairs exist only in the supplied epithelial context.

Measured: non-dividing primary human hepatocyte half-lives 60.3 and
70.6 h (PMID 29449567, Data 2 row 7175, gene-level match). No
hours-to-T mapping exists here, so this only motivates a loss slower
than the 10 to 20 T used for most free factors. Assumed: 50 T free
lifetime, a standing supply giving 0.5 U, PATJ binding scales
1/(U T) and 0.5/T, no affinity difference between the paralogs.
Direct MUPP1 contacts with claudin and JAM tails, and the neuronal
NMDAR, SynGAP and CaMKII complex (PMID 15312654) are not modeled.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_patj import PatjBridge
from runs.contributions.l06_crb3 import pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuppContact(PatjBridge):
    source = (
        "Roh et al. 2002; Adachi et al. 2009. Same L27 site as PATJ. "
        "Borrow the PATJ 1/(U T) capture and 0.5/T escape."
    )


free = cell.stock(cytosol, "available_mpdz", U)
alternative = cell.stock(cytosol, "crb3a_pals1_mpdz", U)
parts: tuple[Component, ...] = (
    MuppContact(receptor=pair, matrix=free, bound=alternative).named("l05_crb3a_pals1_mpdz"),
    # Capture and first-order loss both draw on free MUPP1.
    Access(pool=free).named("l05_available_mpdz_access"),
    synthesis(free, 0.01 * U / T, source="Assumed standing supply balancing loss at 0.5 U. No Translation exists."),
    degradation(free, 0.02 / T, source=(
        "Assumed 50 T free lifetime, slower than most factors here, "
        "following the long measured hepatocyte half-life. Not a "
        "conversion of hours."
    )),
)
start: dict[Stock, Quantity] = {free: 0.5 * U, alternative: 0 * U}
