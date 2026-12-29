"""Give ID4 the EGR2, NAB2 and NuRD silencing already built for ID2.

R-HSA-9612534. Mager et al. 2008 (PMID 18456662), myelinating
peripheral nerve: the Egr2/NAB complex actively represses Id2 and Id4,
and CHD4 is found at both promoters. PMID 16574654: NAB2 represses by
contacting the CHD4 subunit of NuRD. The event also cites PMID
16034366 and PMID 10611221, not consulted here. Rodent nerve and cell
data, transferred as direction to a human Schwann-like state. No rate
or occupancy is taken from them.

l04_id2_egr2 covers ID2 and left ID4 open because the cell had no ID4
promoter. Add one here with the same form: a vacant or EGR2-occupied
promoter templates nuclear ID4 RNA until one NAB2 and one NuRD load
together, which stops it until they leave. Held NuRD keeps its H3K27
deacetylase activity on the shared pool. EGR2 alone is assumed not to
change output, as for ID2.

PMID 9838043 describes Id4 as a dominant negative helix-loop-helix
protein that antagonises DNA-binding bHLH factors. Assume nuclear ID4
pairs with HEB beta as ID2 does in l12_zbtb18. That pairing is by
family analogy and has no ID4-specific measurement here.

With EGR2 and NAB2 present ID4 RNA, message and protein fall, so more
HEB is left for MYOD1. Each silenced promoter withholds one EGR2 from
MPZ, HOXB3 and ID2, one NAB2 from its other masks and one NuRD from
its other targets. The promoter cohort and EGR2 default to zero, so
the route is silent until both are supplied. Sum vacant + occupied +
silenced for the promoter. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l04_id2_egr2 as sibling, l12_zbtb18 as locus
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_adar2 import HostDelivery, tap
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l07_nab2 import chain as nab2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_myod1 import MyodPairing, heb
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import acetylated, cell, nucleus, nurd, unmarked
from runs.protein_turnover import degradation


class Id4Template(locus.ID2Template):
    source = (
        "PMID 18456662. Assume vacant and EGR2-only promoters give the "
        "same background Pol II output as the ID2 promoter."
    )


class Id4Pairing(MyodPairing):
    source = (
        "PMID 9838043, family analogy with ID2. Match the ID2 and MYOD1 "
        "1/(U T) capture and 2 T residence on HEB beta."
    )


vacant, occupied, silenced, rna, loaded, inhibitor, held = nuclear = tuple(
    cell.stock(nucleus, name, U) for name in (
        "id4_promoter", "id4_promoter_egr2", "id4_promoter_egr2_nab2_nurd", "id4_rna",
        "id4_tap", "free_id4", "id4_heb_beta",
    )
)
message, inactive, engaged = cytoplasmic = tuple(
    cell.stock(cytosol, name, U) for name in ("id4_message", "inactive_id4_message", "id4_ribosomes")
)
parts: tuple[Component, ...] = (
    sibling.EgrTwoBinding(free=egr2, vacant=vacant, bound=occupied, opened=ac.opened,
                          closed=ac.closed).named("l04_id4_egr2_binding"),
    *(Id4Template(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=state, message=rna).named(label)
      for state, label in ((vacant, "l04_id4_template"), (occupied, "l04_id4_egr2_template"))),
    sibling.CorepressorLoading(occupied=occupied, adaptor=nab2, remodeler=nurd,
                               silenced=silenced).named("l04_id4_nab2_nurd_loading"),
    sibling.HeldErasure(catalyst=silenced, substrate=acetylated,
                        recovered=unmarked).named("l04_id4_nurd_erase"),
    # EGR2 release and loading both draw the occupied promoter, owned here.
    RemodelerAccess(pool=occupied).named("l04_id4_promoter_egr2_access"),
    HostDelivery(nuclear=rna, receptor=tap.pair, loaded=loaded, message=message).named("l04_id4_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_id4_decay"),
    # Effective completion includes rapid nuclear entry. Translation is the only source.
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=inhibitor).named("l04_id4_translation"),
    Id4Pairing(scaffold=inhibitor, partner=heb, assembled=held).named("l04_id4_heb_pairing"),
    RemodelerAccess(pool=inhibitor).named("l04_id4_access"),
    degradation(inhibitor, 0.1 / T, source="Match the ID2 and HEB free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, *cytoplasmic)}
