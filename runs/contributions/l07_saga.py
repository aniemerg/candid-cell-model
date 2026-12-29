"""A finite additional acetyl-CoA allocation for nuclear KAT2A-SAGA.

CPX-900 Description supports H3 acetylation with acetyl-CoA. Human GCN5
biochemistry (PMC4661412, purified complexes and histone substrates)
motivates tracking active assembled SAGA rather than isolated KAT2A.
H3K9 is a candidate output, not an exclusive substrate. Count a distinct
lysine on the same four H3 equivalents, independently of K27 occupancy.

The extra donor allocation starts empty to retain the CREBBP-only reader
comparison. For a donor-limited example supply 0.5 U to acetyl_coa versus
4 U for one equivalent per site. Other writers retain their buffered supply.
No inference about total cellular acetyl-CoA follows from this allocation.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs import acetylation as ac
from runs.contributions.l07_kmt2a import me2
from runs.nuclear_inventory import brd4_bound, cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SagaAcetylation(Component):
    source = (
        "CPX-900, assume dilute substrates and CREBBP-scale activity at 1 U donor. "
        "Remodeler assistance is implicit in the active pool. Ignore K9 loss over 4 T."
    )
    enzyme: Stock = reads_amount(U)
    # PMC3160252, human SGF29 Tudor binding and yeast SAGA recruitment.
    # Hypothesize rapid human recruitment. At 4 U K4me2, local encounter
    # frequency doubles. This changes access without creating extra enzyme.
    dimethyl: Stock = reads_amount(U)
    recruitment = parameter(0.25 / U, nonnegative=True)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    write = cycle(
        rate=activity * enzyme * donor * acceptor * (1 + recruitment * dimethyl),
        per_cycle=[spend(1, donor), spend(1, acceptor), form(1, marked), form(1, coa)],
        publish_extent=True,
    )


class K9Recruitment(Component):
    source = (
        "O60885 GO:0140072 IDA 61061. Assume K9ac and K27ac give equal "
        "recruitment per U, sharing BRD4 and synthetic docks. The existing "
        "BRD4 release returns all readers. A 2/T free-reader ceiling mirrors "
        "DockAccess and bounds simultaneous demand."
    )
    signal: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    docks: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=ceiling * free, grant=proportional)
    recruit = cycle(
        rate=ac.brd4.association * free * docks * signal,
        per_cycle=[spend(1, free), spend(1, docks), form(1, recruited)],
        publish_extent=True,
    )


saga = cell.stock(nucleus, "active_kat2a_saga", U)
acetyl_coa = cell.stock(nucleus, "saga_acetyl_coa", U)
coa = cell.stock(nucleus, "saga_released_coa", U)
k9_free = cell.stock(nucleus, "h3k9_free", U)
k9_ac = cell.stock(nucleus, "h3k9_ac", U)
start: dict[Stock, Quantity] = {
    saga: 1 * U, acetyl_coa: 0 * U, coa: 0 * U, k9_free: 4 * U, k9_ac: 0 * U,
}
supply = synthesis(saga, 0.05 * U / T, source="Assume assembly balances loss at 1 U.")
loss = degradation(saga, 0.05 / T, source="Assume 20 T mean lifetime, slow versus 4 T run.")
writer = SagaAcetylation(enzyme=saga, dimethyl=me2, donor=acetyl_coa, acceptor=k9_free, marked=k9_ac, coa=coa)
reader = K9Recruitment(
    signal=k9_ac, free=ac.brd4_free, docks=ac.free_ac_docks, recruited=brd4_bound,
)
parts: tuple[Component, ...] = (supply, loss, writer, reader)
