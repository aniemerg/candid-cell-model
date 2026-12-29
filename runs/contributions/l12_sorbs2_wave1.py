"""doi:10.1038/s12276-022-00918-6. WAVE1 opposes nArgBP2
self-association in neurons. Select accessible WAVE1 in assembled
WRC, and approximate sequestration by reversible pair formation
without inferring a phase boundary. Assume local presentation to
the existing RAC3 route and release of scaffold on handoff.

At equal WRC compare SYNJ1 availability, CDK5 marking and Arp2/3
recruitment across nArgBP2 inputs. Count two scaffolds per pair,
one scaffold and one WRC per encounter. Transfer RAC3 with GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_sorbs2 import free, ArgBinding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rac3 import active, wrc, engaged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldPartition(Component):
    source = (
        "Match WAVE2 encounter 1/(U T) with identical pair symmetry "
        "and 2 T residence. Assume doubled RAC encounter at local "
        "scaffolds. No catalytic gain after handoff."
    )
    mobile: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    rac: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    on = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    local = parameter(2 / (U * T), nonnegative=True)
    associate = cycle(rate=on * mobile * mobile, per_cycle=[spend(2, mobile), form(1, pair)])
    disperse = cycle(rate=off * pair, per_cycle=[spend(1, pair), form(2, mobile)])
    deliver = cycle(rate=local * held * rac,
                    per_cycle=[move(1, held, product), spend(1, rac), form(1, mobile)], publish_extent=True)


pair = cell.stock(cytosol, "nargbp2_self_pair", U)
held = cell.stock(cytosol, "nargbp2_wave1_complex", U)
parts: tuple[Component, ...] = (
    ArgBinding(first=free, second=wrc, pair=held).named("nargbp2_wave1"),
    Access(pool=held).named("nargbp2_wave1_access"),
    ScaffoldPartition(mobile=free, pair=pair, held=held, rac=active, product=engaged).named("sorbs2_wave1_scaffoldpartition"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, held: 0 * U}
