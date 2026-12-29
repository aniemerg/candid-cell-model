"""CPX-3271. Supply two existing cardiac IKs compositions.

Copy numbers unresolved in Complex Portal. PMC2973890 supports
variable auxiliary occupancy. Choose the l08_kcnq1 4:4 and
l12_yotiao 4:2 cohorts as competing destinations. Assume a silent
assembly intermediate eligible for another pair of KCNE1 chains or
for commitment to the scaffolded channel. This routing convention
does not establish that Yotiao selects a particular stoichiometry.

Replace preassembled channel pulses with equivalent precursor amounts.
Compare total outward potassium transfer and Na/K pump recovery at
fixed pore supply with varied KCNE1 availability. Include intermediate
and both channel families in the pore count. Each holds one tetramer,
the intermediate and scaffolded states hold two auxiliaries and the
unscaffolded mature channel holds four. Count one Yotiao per anchored
state. No new membrane area, voltage or protein turnover model.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_kcnq1 import closed
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_yotiao import closed as anchored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AuxiliaryChoice(Component):
    source = (
        "Assume pairwise capture in 1 T at 2 U KCNE1, and Yotiao "
        "capture in 1 T at 1 U scaffold. Lump final surface delivery "
        "into commitment. Stable on the shared gating timescale."
    )
    pore: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    pair = parameter(0.5 / (U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    start_pair = cycle(rate=pair * pore * auxiliary,
                       per_cycle=[move(1, pore, partial), spend(2, auxiliary)])
    fill = cycle(rate=pair * partial * auxiliary,
                 per_cycle=[move(1, partial, channel), spend(2, auxiliary)], publish_extent=True)
    retain = cycle(rate=bind * partial * scaffold,
                   per_cycle=[move(1, partial, anchored), spend(1, scaffold)], publish_extent=True)


pore, aux, partial, scaffold = states = tuple(cell.stock(cytosol, name, U) for name in (
    "assembly_kcnq1_tetramer", "assembly_kcne1_chains", "iks_partial_4_2", "available_iks_yotiao",
))
parts: tuple[Component, ...] = (
    AuxiliaryChoice(pore=pore, auxiliary=aux, partial=partial, scaffold=scaffold,
                    channel=closed, anchored=anchored),
    Access(pool=aux).named("kcne1_chain_access"),
    Access(pool=partial).named("iks_intermediate_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
