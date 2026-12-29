"""Feed NAMPT from the shared reversible RPIA branch.

At matched ribulose input compare l02_rpel1.route.iso set to zero
against its default. Follow NAMPT recovery and ATP use alongside
the competing PGM2 route. Each PRPP carries one ribose and the two
terminal phosphates of ATP until NAMPT releases diphosphate.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, move, parameter, reads_amount, reads_flow
from runs.contributions.l02_rpel1 import route
from runs.contributions.l05_adprm import r5p
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l12_nampt import prpp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RiboseActivation(Component):
    source = (
        "R03 P49247 GO:0004751. PMID 3079759 redetermined R5P/Ru5P "
        "equilibrium ratio 1.20 under physiological conditions in a rat "
        "liver study. Borrow this isolated ratio for the existing symmetric "
        "RPIA pair before allocation. PMC1698673 human PRPS1 supports "
        "pyrophosphoryl transfer from MgATP. Buffer Mg and allosteric "
        "activation, count active sites, and assume fast nuclear access "
        "as for ATP in l12_nampt. Match its 0.5 U/T at unit stocks."
    )
    reverse: Flow = reads_flow(U / T)
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    residue: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ratio = parameter(1.2, within=(0.001, 1000))
    bias = control(target=reverse, replace=reverse.baseline / ratio)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * sugar * donor,
                     per_cycle=[move(1, sugar, product), move(1, donor, residue)],
                     publish_extent=True)


prps1 = cell.stock(cytosol, "active_prps1_sites", U)
activation = RiboseActivation(reverse=route.reverse_iso, enzyme=prps1, sugar=r5p,
                             donor=atp_c, residue=amp, product=prpp)
parts: tuple[Component, ...] = (
    activation,
    synthesis(prps1, 0.1 * U / T, source="Assume unit active site maintenance as for RPIA."),
    degradation(prps1, 0.1 / T, source="Borrow illustrative RPIA mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {prps1: 1 * U}
