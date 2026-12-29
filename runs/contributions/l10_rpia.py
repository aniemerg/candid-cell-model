"""ADP competes for the PRPS1 sites shared by RPIA and ribokinase.

Compare NAMPT recovery at fixed pentose input and variable ADP binding.
Include bound ADP in the nucleotide total and occupied sites in the
PRPS1 balance. Only l01_rbks owns synthesis, free-site degradation and
the R5P + ATP to PRPP + AMP reaction. Bound sites are protected.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow, spend
from runs.contributions.l01_rbks import prps1
from runs.contributions.l02_rpel1 import route
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RibosePartition(Component):
    source = (
        "P49247 GO:0004751. PMID 3079759 redetermined R5P/Ru5P "
        "equilibrium ratio 1.20 under physiological conditions in a rat "
        "liver study. Borrow this isolated ratio for the existing symmetric "
        "RPIA pair before allocation."
    )
    reverse: Flow = reads_flow(U / T)
    ratio = parameter(1.2, within=(0.001, 1000))
    bias = control(target=reverse, replace=reverse.baseline / ratio)


class PrpsFeedback(Component):
    source = (
        "P60891 RHEA:15609. PMID 7593598 Table II normal recombinant "
        "human PRPS1 Km ATP 23 and R5P 54 micromolar are substrate values, "
        "not ADP affinities. doi:10.1038/s41594-023-00921-z human PRPS1 "
        "filament structures support phosphate versus ADP occupancy. "
        "Count one inhibitory ADP per active-site equivalent. Use l01_rbks "
        "1 U Pi midpoint for rapid protection by phosphate. Assume unit U "
        "ADP midpoint without Pi, 1 T residence and fixed assembly state."
    )
    enzyme: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    inhibit = cycle(rate=binding * enzyme * adp * (1 * U) / (1 * U + pi),
                    per_cycle=[spend(1, adp), move(1, enzyme, occupied)],
                    publish_extent=True)
    restore = cycle(rate=release * occupied,
                    per_cycle=[form(1, adp), move(1, occupied, enzyme)])


occupied = cell.stock(cytosol, "prps1_allosteric_adp", U)
feedback = PrpsFeedback(enzyme=prps1, occupied=occupied, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    RibosePartition(reverse=route.reverse_iso), feedback,
    Access(pool=prps1).named("prps1_access"),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
