"""At matched free arachidonate compare ALOX12 oxidation with
LPCAT2 delivery and CPT1 use. Each activation transfers a C20 chain
to CoA and releases AMP and PPi. Retain the separate FATP4 route.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_fads1 import acyl
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_linoleate_cpt import LongAcidActivation
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l11_alox12 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ArachidonateActivation(LongAcidActivation):
    source = (
        "MAR00409 RHEA:19714. DOI 10.1248/bpb.b19-00085 recombinant "
        "human ACSL4 variants support arachidonate acceptance. Count "
        "cytosol-facing active sites at low combined PUFA occupancy. "
        "Borrow ACSL1 coefficient 1/(U³ T), buffered Mg. No measured "
        "isoform abundance or acyl channel preference assigned."
    )


active = cell.stock(cytosol, "active_acsl4", U)
parts: tuple[Component, ...] = (
    ArachidonateActivation(enzyme=active, acid=acid, free=coa, acyl=acyl,
                           atp=atp_c, amp=amp, ppi=ppi),
    synthesis(active, 0 * U/T, source="Optional active membrane ACSL4 delivery."),
    degradation(active, 0.1/T, source="Borrow ACSL1 active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
