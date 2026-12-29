"""R-HSA-5690886, PMID 12200453. The TFRC 3' region binds both
IRPs across multiple elements. Approximate a protective occupancy
threshold with one effective site, holding other sites implicit.
Use the apo ACO1 pool only, separate from l10_idh1 holo enzyme.
Only unmarked, uncommitted IRP2 competes here. Model stabilization
by excluding occupied messages from terminal loss, with equal
translation across all three states. Assume rapid maturation to one
surface binding site per translated subunit, dimerization implicit.

At equal TFRC message and IRP2 compare 0 and 1 U apo ACO1 for
IRP2 available to FBXL5, ferritin repression and iron delivery.
Count each occupied message with its IRP. Shared ribosomes complete
through one exit, returning one ribosome per new receptor site.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_ireb2 as irp2, translation as tr
from runs.contributions.l01_tfr2 import tfrc
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l07_gap43 import PlainInitiation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ProtectedStart(PlainInitiation):
    source = "Borrow normal loading of 1/(U T) for occupied templates."


apo, message, first, second, busy, inactive = (
    cell.stock(cytosol, name, U) for name in (
        "apo_aco1", "tfrc_message", "tfrc_irp1", "tfrc_irp2", "tfrc_ribosomes", "tfrc_inactive",
    )
)
parts: tuple[Component, ...] = (
    synthesis(apo, 0 * U / T, source="Optional additional RNA-binding cohort. No Fe-S exchange."),
    degradation(apo, 0.02 / T, source="Borrow 50 T mitotic protein lifetime."),
    Access(pool=apo).named("apo_aco1_access"),
    Access(pool=message).named("tfrc_message_access"),
    # Existing l06_fbxl5_ireb2 owns IRP2 allocation. Borrow equal
    # 2/(U T) binding and 0.5/T release without fitting multivalency.
    *(part for name, factor, held in (("irp1", apo, first), ("irp2", irp2.free, second)) for part in (
        CapPartner(cap=message, partner=factor, occupied=held).named("tfrc_bind_" + name),
        ProtectedStart(message=held, free=tr.free, engaged=busy,
                       loading=1 / (U * T)).named("tfrc_start_" + name),
    )),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=tfrc).named("translate_tfrc"),
    tr.MessageDecay(message=message, inactive=inactive).named("tfrc_message_loss"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (apo, message, first, second, busy, inactive)}
