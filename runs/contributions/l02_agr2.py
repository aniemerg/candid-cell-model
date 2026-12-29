"""Optional goblet-cell ER pulse. O95994 and PMC2678445 (mouse
intestinal phenotype and mixed disulfide experiments) motivate a
transient folding intermediate. Assume one AGR2 per selected chain
and buffered ER redox. Track two chains per dimer through Golgi
arrival. Borrow one shared COPII slot per dimer as effective capacity
for large cargo, without specifying carrier geometry. Compare coat
availability for other cargo at matched MUC2 input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MucinFolding(Component):
    source = (
        "Assume 1 T association at unit AGR2, 2 T processing and "
        "effective second-order C-terminal pairing at 0.5/(U T). "
        "Lump intrachain rearrangements into productive release."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    associate = parameter(1 / (U * T), nonnegative=True)
    resolve = parameter(0.5 / T, nonnegative=True)
    pair = parameter(0.5 / (U * T), nonnegative=True)
    bind = cycle(rate=associate * enzyme * chain,
                 per_cycle=[move(1, chain, mixed), spend(1, enzyme)])
    release = cycle(rate=resolve * mixed, per_cycle=[move(1, mixed, folded), form(1, enzyme)])
    assemble = cycle(rate=pair * folded * folded,
                     per_cycle=[spend(2, folded), form(1, dimer)], publish_extent=True)


active, chain, mixed, folded, dimer, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_agr2", "er_muc2_nascent", "er_agr2_muc2", "er_muc2_folded", "er_muc2_dimer",
        "copii_muc2_dimer", "outbound_muc2_dimer", "golgi_muc2_dimer",
    )
)
parts: tuple[Component, ...] = (
    MucinFolding(enzyme=active, chain=chain, mixed=mixed, folded=folded, dimer=dimer),
    coat.Budding(cargo=dimer, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("muc2_export"),
    Access(pool=active).named("agr2_capture_or_loss"),
    synthesis(active, 0 * U / T, source="Pulse only unless goblet-cell supply specified."),
    degradation(active, 0.1 / T, source="Assume 10 T free AGR2 lifetime, protected while bound."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
