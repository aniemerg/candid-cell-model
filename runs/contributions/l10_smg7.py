"""An explicit SMG7 route between l04_smg1 and l04_dcp2.

Q92540 GO:0000184 and GO:0170010. PMID 24115769, human cell and
interaction assays, supports POP2 recruitment by SMG5-SMG7 and subsequent
decapping. Use an additional finite SMG5-SMG7 cohort alongside the
existing effective handoff. Interpret that handoff as background clearance
capacity when comparing pulses. Only l10_upf3b-selected or explicitly
supplied qualifying messages enter. No new transcript eligibility rules.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l04_smg1 import marked, committed, upf1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurveillanceHandoff(Component):
    source = (
        "Assume one preassembled heterodimer per marked RNA, with bound UPF1. "
        "Pool tail shortening into one POP2-dependent step before DCP2. "
        "Tail fragments and UPF1 dephosphorylation implicit as in surveillance. "
        "Assume 1 T capture at unit dimer and 0.5 T processing at unit POP2."
    )
    dimer: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    outgoing: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    shortening = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(incoming, capacity=ceiling * incoming, grant=proportional)
    available = share(dimer, capacity=ceiling * dimer, grant=proportional)
    capture = cycle(
        rate=binding * dimer * incoming,
        per_cycle=[spend(1, dimer), spend(1, incoming), form(1, occupied)],
    )
    commit = cycle(
        rate=shortening * occupied * enzyme,
        per_cycle=[spend(1, occupied), form(1, dimer), form(1, reader), form(1, outgoing)],
        publish_extent=True,
    )


dimer = cell.stock(cytosol, "available_smg5_smg7", U)
pop2 = cell.stock(cytosol, "nmd_active_pop2", U)
bound = cell.stock(cytosol, "smg5_smg7_upf1_rna", U)
handoff = SurveillanceHandoff(dimer=dimer, enzyme=pop2, incoming=marked, occupied=bound,
                              reader=upf1, outgoing=committed)
parts: tuple[Component, ...] = (
    handoff,
    *(part for enzyme in (dimer, pop2) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced free supply at 1 U."),
        degradation(enzyme, 0.1 / T, source="Borrow 10 T free lifetime from l04_smg1."),
    )),
)
# Count bound with both RNA and UPF1 when comparing DCP2 clearance times.
start: dict[Stock, Quantity] = {dimer: 1 * U, pop2: 1 * U, bound: 0 * U}
