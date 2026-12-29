"""Return active cytosolic JNK to the MKK4 and MKK7 substrate pools.

At fixed MKK4 pulse compare MARCKSL1 phosphorylation and ATP consumed
in reactivation. Count two bound phosphates per active JNK, one per
primed JNK and none per unmarked JNK. Include external active supply
and retirement separately when balancing this open pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_marcksl1 import jnk
from runs.contributions.l11_lzk import primed
from runs.contributions.l12_mlk3 import unmarked
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JnkReset(Component):
    source = (
        "Q9BY84 RHEA:10684 PMID 11489891 MKP7 activity against JNK. "
        "Assume distributive tyrosine-first removal to reverse the "
        "modeled MKK7/MKK4 order, with equal dilute site rates matching "
        "unit MKK4 transfer at unit ATP. Buffered water. Assume 2/T "
        "access for competition with retirement or kinase reactivation."
    )
    enzyme: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    active_access = share(dual, capacity=ceiling * dual, grant=proportional)
    primed_access = share(mono, capacity=ceiling * mono, grant=proportional)
    tyrosine = cycle(rate=activity * enzyme * dual,
                     per_cycle=[move(1, dual, mono), form(1, pi)], publish_extent=True)
    threonine = cycle(rate=activity * enzyme * mono,
                      per_cycle=[move(1, mono, bare), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_cytosolic_dusp16", U)
parts: tuple[Component, ...] = (
    JnkReset(enzyme=enzyme, dual=jnk, mono=primed, bare=unmarked, pi=phosphate_c),
    synthesis(enzyme, 0 * U / T, source="Optional cytosolic phosphatase pulse."),
    degradation(enzyme, 0.1 / T, source="Borrow JNK 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
