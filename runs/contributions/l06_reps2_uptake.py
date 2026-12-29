"""Q8NFH8 REPS2 (POB1). Epsin held on the EH domain feeds insulin receptor uptake.

PMID 10393179 (Nakashima et al. 1999, EMBO J; A431 cells for EGF and
CHO-IR cells for insulin): POB1 binds RalBP1, its EH domain binds
epsin and Eps15 directly, and POB1 deletion mutants inhibit
internalization of EGF and insulin while transferrin uptake is
unaffected. PMID 9422736 identified POB1 as the RalBP1 partner.

l12_reps2 owns free REPS2 and its ASAP1 contact, and l12b_reps2_rala
carries the RalBP1 and RalA side. The coat side was missing. One free
REPS2 takes one free epsin-1 (l11_ubqln2 epn1) through the EH domain,
and the pair adds a ligand-dependent entry route for phosphorylated
surface INSR (l06_insr active) at the DAB2 pits that route already
uses. Transferrin-type constitutive uptake is not touched.

What is redistributed: active INSR moves from the surface to the
internal pool faster when the pair is present, which shortens the
surface signal read by GLUT4 release, LAR and the GRB adaptors. Epsin-1
held by REPS2 leaves the free pool, so UBQLN2 and the arrestin cargo
selection that reads free epsin-1 see less of it. REPS2 held here is
not available to ASAP1 or RalBP1.

Off without REPS2, which starts at zero. Compare internalized INSR,
GLUT4 release and arrestin cargo selection across REPS2 at matched
insulin and epsin-1. The pair counts once toward REPS2 and epsin-1.
The EGF receptor and Eps15 are named by the source and not modeled
here.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_insr import active, internal, pit
from runs.contributions.l11_ubqln2 import epn1
from runs.contributions.l12_reps2 import reps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EhEpsinCapture(TransContact):
    source = (
        "PMID 10393179, direct EH domain binding to epsin. No affinity "
        "measured. Assumed 1:1 with the 1/(U T) capture and 2 T "
        "residence of the borrowed contact class, the scales l11_ubqln2 "
        "uses for its own epsin-1 contact."
    )


class LigandDependentEntry(Component):
    source = (
        "PMID 10393179: POB1 fragments block insulin internalization in "
        "CHO-IR cells. The size of the REPS2-dependent share is not "
        "measured. Assumed: an added route at 1/(U U T), equal to the "
        "l06_insr entry at unit pits when 1 U of pair is present. The "
        "pair is read and retained. Its ride with the vesicle and return "
        "on uncoating are pooled, as are RalBP1 and nucleotide costs. "
        "Receptors keep their phosphate through entry as in l06_insr."
    )
    pair: Stock = reads_amount(U)
    pits: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(1 / (U * U * T), nonnegative=True)
    enter = flow(source=surface, target=inside, rate=entry * pair * pits * surface,
                 publish_total=True)


pair = cell.stock(cytosol, "reps2_epn1", U)
parts: tuple[Component, ...] = (
    EhEpsinCapture(receptor=reps, sites=epn1, occupied=pair).named("l06_reps2_epn1_capture"),
    LigandDependentEntry(pair=pair, pits=pit, surface=active,
                         inside=internal).named("l06_reps2_insr_entry"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}
