"""Q13617 and PMID 15601820, mammalian VHL-CUL2-RBX1
association. Extend the l06_egln1 nuclear recognition pulse through
turnover with an optional neddylated core. Select substrate-first
assembly as an illustrative order. Recovery of VHL-Elongin B/C
permits further recognition or dissociation for PIAS4 access.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_egln1 import occupied, bound
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class VHLCommitment(Component):
    source = (
        "Assume one active core per occupied VHL complex at the "
        "1/(U T) encounter and 1/T escape scales of EGLN1 recognition. "
        "Borrow one effective donor package and 1 T transfer at "
        "unit donor from SPOP. Assume core exchange upon product release."
    )
    core: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=association * core * recognized,
                   per_cycle=[move(1, recognized, assembled), spend(1, core)])
    release = cycle(rate=off * assembled,
                    per_cycle=[move(1, assembled, recognized), form(1, core)])
    commit = cycle(rate=activity * assembled * donor,
                   per_cycle=[move(1, assembled, tagged), spend(1, donor),
                              form(1, core), form(1, receptor)], publish_extent=True)


core, assembled, tagged, busy, products = (
    cell.stock(nucleus, name, U) for name in (
        "active_cul2_rbx1", "crl2_vhl_hif2a", "tagged_hydroxy_hif2a",
        "proteasome_hif2a", "hydroxy_hif2a_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    VHLCommitment(core=core, recognized=occupied, assembled=assembled,
                  receptor=bound, donor=nuclear_donor, tagged=tagged),
    Access(pool=core).named("cul2_rbx1_access"),
    Access(pool=occupied).named("vhl_hif2a_access"),
    Access(pool=assembled).named("crl2_vhl_hif2a_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=busy).named("deliver_hif2a"),
    Process(bound=busy, free=nuclear_slots, products=products).named("process_hif2a"),
    synthesis(core, 0 * U / T, source="Optional activated nuclear core pulse."),
    degradation(core, 0.1 / T, source="Borrow 10 T idle CRL2 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (core, assembled, tagged, busy, products)}
