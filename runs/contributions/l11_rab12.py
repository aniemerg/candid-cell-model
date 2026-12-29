"""Divert part of the slow TFRC return cohort to lysosomes.

With ERC entry enabled in SlowRecycling, vary active Rab12 and follow
surface TFRC recovery and later iron uptake. Count one receptor and one
apo-transferrin per diverted complex. No second release of iron.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l01_rab15 import waiting
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l11_dennd3 import active
from runs.nuclear_inventory import cell


class ReceptorSorting(Component):
    source = (
        "Matsui et al., Small GTPase Rab12 regulates constitutive "
        "degradation of transferrin receptor, and PMID 22279614. "
        "Assume ERC access for the DENND3-activated Rab12 pool. "
        "Assume apo ligand accompanies its receptor to the lysosomal "
        "boundary. Borrow 2/T access from Rab15 and take one tenth "
        "of its return rate at 1 U Rab12 for slow attrition. "
        "Rab12 nucleotide turnover belongs to Rab12Mobilization."
    )
    erc: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sorting = parameter(0.05 / (U * T), nonnegative=True)
    access = share(erc, capacity=ceiling * erc, grant=proportional)
    divert = flow(source=erc, target=terminal, rate=sorting * rab * erc, publish_total=True)


terminal = cell.stock(lysosome, "lysosomal_tfrc_apo", U)
parts: tuple[Component, ...] = (ReceptorSorting(erc=waiting, rab=active, terminal=terminal).named("rab12_receptorsorting"),)
start: dict[Stock, Quantity] = {terminal: 0 * U}
