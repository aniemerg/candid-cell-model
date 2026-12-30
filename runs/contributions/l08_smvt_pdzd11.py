"""Put SLC5A6 at the apical surface only when PDZD11 is free to hold it.

R-HSA-199219 lists PDZD11 (Q5EBL8) in the catalyst group of the SMVT
cotransport step alongside SLC5A6 (Q9Y289), and the event's own
reference PMID 21183659 is the PDZD11 interaction with the transporter
tail that surface expression of SLC5A6 depends on. The transport
chemistry is already owned by l08_smvt, which moves R-lipoate or
pantothenate with two Na, and by l03_btd, which adds the biotin leg on
the same carrier. Neither has a producer for the apical carrier: its
synthesis is zero, so the pool only ever falls. This module owns the
missing surface delivery and makes it conditional on the free PDZD11
pool of l05_pdzd11.

What sees the change. The adaptor is shared: every copy held by a
surface transporter is one that cannot dock on junctional PLEKHA7 and
lock ADAM10 in l05_pdzd11, so biotin entry and ADAM10 availability for
Notch and cadherin shedding compete for the same pool. Downstream of
delivery, the carrier sets how fast extracellular biotin, lipoate and
pantothenate fall while the cytosolic pools rise and the Na gradient is
spent, which l10_nak must repay; the delivered biotin then limits HLCS
loading of ACC1 (l05_acaca), ACC2 (l06_hlcs_acc2), PC, PCCA and MCC.

Copies per cell support the direction, not the scale: primary human
hepatocyte medians of 3 (PMID 35579278, EV2 Tab3) give SLC5A6 8.31e+05
(row 10215) against PDZD11 4.45e+05 (row 6130), about 1.9 transporters
per adaptor, with no compartment fraction, ploidy or copies-per-U
mapping, and PDZD11 also owes copies to its junctional roles.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_pdzd11 import free as adaptor
from runs.contributions.l08_smvt import carrier
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmvtSurfaceDelivery(Component):
    source = (
        "Borrow the assumed 1/(U T) adaptor binding coefficient from the "
        "PLEKHA7 docking of l05_pdzd11, since no association rate is "
        "reported for either contact. One adaptor per delivered "
        "transporter: the stoichiometry of the complex is not resolved, "
        "and a PDZ domain binding one C-terminal tail is the minimal "
        "reading. The step lumps exit from the internal pool, apical "
        "sorting and insertion into one bimolecular event, so it absorbs "
        "every trafficking stage between synthesis and the surface. "
        "Delivery is irreversible here: retrieval of surface SLC5A6 is "
        "not separated from its loss, which l08_smvt owns."
    )
    internal: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    deliver = cycle(
        rate=binding * internal * adaptor,
        per_cycle=[move(1, internal, surface), move(1, adaptor, held)],
        publish_extent=True,
    )


class AdaptorRecovery(Component):
    source = (
        "The adaptor is not consumed. Return held PDZD11 at the same "
        "0.1/T surface residence l08_smvt borrows from SGLT1, so the "
        "held pool tracks the carrier it is bound to and the adaptor is "
        "freed when the transporter is retired. Assumed, and replaceable "
        "with a measured retrieval rate; no human figure is available."
    )
    held: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    recovery = parameter(0.1 / T, nonnegative=True)
    recycle = cycle(rate=recovery * held, per_cycle=[move(1, held, adaptor)], publish_extent=True)


internal = cell.stock(cytosol, "internal_slc5a6", U)
held = cell.stock(cytosol, "slc5a6_bound_pdzd11", U)
parts: tuple[Component, ...] = (
    SmvtSurfaceDelivery(internal=internal, adaptor=adaptor, surface=carrier,
                        held=held).named("l08_smvt_surface_delivery"),
    AdaptorRecovery(held=held, adaptor=adaptor).named("l08_smvt_adaptor_recovery"),
    # Assumed effective supply: no Translation exists for SLC5A6, so one
    # rate absorbs transcription, translation and ER to Golgi transit.
    # 0.1 U/T balances the assumed loss below at 1 U of internal
    # transporter, before any is drawn off to the surface.
    synthesis(internal, 0.1 * U / T, source="Assumed effective supply of newly made SLC5A6."),
    # Assumed 20 T lifetime for the pre-surface pool, longer than the
    # 10 T surface residence l08_smvt borrows from SGLT1, since internal
    # transporter is not exposed to surface retrieval.
    degradation(internal, 0.05 / T, source="Assume 20 T internal SLC5A6 lifetime."),
)
# Adaptor accounting: free PDZD11 of l05_pdzd11 is conserved over free,
# junctional, ADAM10-locked, held here, and its own loss, which applies
# to the free form only. Delivery adds no policy: free PDZD11 already
# carries one in l05_pdzd11, and the apical carrier is spent only by the
# degradation l08_smvt owns.
# Illustrative comparison, not a prediction: hold the extracellular
# vitamin pulse and the Na gradient fixed, vary PDZD11 supply in
# l05_pdzd11, and read cytosolic biotin and mobile ADAM10 together.
# Implemented without execution; no run has exercised this.
start: dict[Stock, Quantity] = {internal: 1 * U, held: 0 * U}

parts = (*parts, *shared_draws(internal))
