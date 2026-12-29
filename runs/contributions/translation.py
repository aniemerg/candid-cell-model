"""SC03 cytosolic message lifetime and competition for ribosomes.

All rates, capacities and initial amounts are illustrative. R03 packets
motivate roles only. No transcript specificity or kinetics are inferred.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter,
    proportional, reads_amount, share, spend,
)
from runs import expression_inventory as ex
from runs.nuclear_inventory import cell


class MessageDecay(Component):
    source = (
        "CNOT7 Q9UIV1 Reactome row 914083 (TAS, deadenylation) and XRN1 "
        "Q8IZH2 row 830883 (IEA, deadenylation-dependent decay). Assume "
        "shortening switches off initiation. Lump decapping and digestion "
        "into subsequent clearance. Fragments leave the tracked cohort."
    )
    message: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    shortening = parameter(0.25 / T, nonnegative=True)
    clearance = parameter(0.5 / T, nonnegative=True)
    inactivate = flow(
        source=message, target=inactive, rate=shortening * message, publish_total=True,
    )
    clear = flow(
        source=inactive, target=external("rna_fragments"),
        rate=clearance * inactive, publish_total=True,
    )


class RibosomeAccess(Component):
    source = (
        "CPX-2716 Description (ECO:0000353) links eIF2 to 40S recruitment "
        "during initiation. Assume one finite pool of competent ribosomes "
        "and proportional allocation when initiation demand exceeds capacity."
    )
    free: Stock = reads_amount(U)
    ceiling = parameter(1.5 / T, nonnegative=True)
    sharing = share(free, capacity=ceiling * free, grant=proportional)


class Translation(Component):
    source = (
        "CPX-5223 Description (ECO:0005547, inferred) links 40S to mRNA "
        "decoding. Assume reusable templates allowing multiple starts and "
        "committed ribosomes that finish even after message inactivation "
        "or clearance. One product per completion, with amino acids, energy "
        "and factors implicit. No aborts or separate subunit recycling."
    )
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    initiate = flow(
        source=free, target=engaged, rate=loading * message * free, publish_total=True,
    )
    complete = cycle(
        rate=turnover * engaged,
        per_cycle=[spend(1, engaged), form(1, free), form(1, product)],
        publish_extent=True,
    )


free = cell.stock(ex.cytosol, "free_ribosomes", U)
actb_engaged = cell.stock(ex.cytosol, "actb_ribosomes", U)
aldh2_engaged = cell.stock(ex.cytosol, "aldh2_ribosomes", U)
actb_inactive = cell.stock(ex.cytosol, "actb_inactive_mrna", U)
aldh2_inactive = cell.stock(ex.cytosol, "aldh2_inactive_mrna", U)

access = RibosomeAccess(free=free)
actb_decay = MessageDecay(message=ex.actb_mrna, inactive=actb_inactive).named("actb_decay")
aldh2_decay = MessageDecay(message=ex.aldh2_mrna, inactive=aldh2_inactive).named("aldh2_decay")

# UniProt primary gene fields P60709 (ACTB) and P05091 (ALDH2).
# Assume direct release into the monomer and pre-import pools respectively.
actb = Translation(
    message=ex.actb_mrna, free=free, engaged=actb_engaged, product=ex.actb_protein,
).named("translate_actb")
aldh2 = Translation(
    message=ex.aldh2_mrna, free=free, engaged=aldh2_engaged, product=ex.aldh2_precursor,
).named("translate_aldh2")

parts: tuple[Component, ...] = (access, actb_decay, aldh2_decay, actb, aldh2)
# Start with all modeled capacity free and no pre-existing inactive cohort.
start: dict[Stock, Quantity] = {
    free: 1 * U, actb_engaged: 0 * U, aldh2_engaged: 0 * U,
    actb_inactive: 0 * U, aldh2_inactive: 0 * U,
}
