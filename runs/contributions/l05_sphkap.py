"""Q2M3C7 SPHKAP (SKIP). Holds SPHK1 away from sphingosine.

PMID 12080051 (Lacana et al., J Biol Chem 2002, mammalian cells):
SKIP binds sphingosine kinase 1, and raising SKIP lowers SPHK1
activity and its downstream readouts. PMID 20394097 (Kovanich et al.,
ChemBioChem 2010, heart tissue and binding assays): SKIP is an anchor
specific for the type I regulatory subunits of PKA. Expression is
tissue restricted, so supply is off by default.

Two partners, treated differently. SPHK1 binding has a demonstrated
activity change, so held kinase leaves the active SPHK1 of
l09_sphingosine. Second step: less sphingosine 1-phosphate for
export by SPNS2, the lyase and the phosphatase, more sphingosine
left for its other users, and less ATP drawn. At a fixed SPHK1 pulse
vary SKIP and compare S1P formed. PKA type I binding is a physical
interaction only. An anchored holoenzyme still answers cAMP, and in
a mixed cytosol no amount changes, so no PKA state is added and no
PKA action on SPHK1 is inferred.

Assumed: 1:1 binding at 1/(U T) with 2 T residence, complete
inhibition while held as a limiting case of the reported reduction,
and no access of held kinase to KLHL5 tagging. SPHK1 is conserved
over active + held + its disposal states. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_sphingosine import sk1
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SkipHold(EffectorBinding):
    source = (
        "PMID 12080051. One SPHK1 per anchor. Assumed 1/(U T) capture "
        "and 0.5/T escape, the generic docking scales used here."
    )


anchor = cell.stock(cytosol, "free_sphkap", U)
held = cell.stock(cytosol, "sphkap_sphk1", U)
parts: tuple[Component, ...] = (
    SkipHold(site=anchor, free=sk1, bound=held).named("l05_sphkap_sphk1_hold"),
    # Kinase capture and first-order loss both draw on the free anchor.
    Access(pool=anchor).named("l05_free_sphkap_access"),
    synthesis(anchor, 0 * U / T, source=(
        "Assumed. No Translation exists. Off outside a supplied "
        "SPHKAP-expressing cell such as a cardiomyocyte."
    )),
    degradation(anchor, 0.05 / T, source="Assume 20 T free anchor lifetime, protected while bound."),
)
start: dict[Stock, Quantity] = {anchor: 0 * U, held: 0 * U}
