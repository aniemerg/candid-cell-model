"""Q5SYC1. PMID 19651769 neuronal clavesin coat complexes.
Transfer CLVS1 Sec14 membrane mimic specificity to CLVS2. Test
whether lipid binding precedes coat recruitment. Compare FIG4 access and CLVS1 or CD-MPR use
of AP1A. Restrict to the optional neuronal cohort. Each held site
reserves one PI(3,5)P2 with no hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_clvs1 import adaptor, lattice, bis
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sec14Binding(InhibitorBinding):
    source = "Borrow CLVS1 1/(U T) lipid binding and 0.5/T escape. Assume coat protects lipid."


class CoatCapture(Component):
    source = (
        "Borrow CLVS1 one AP1A and one clathrin unit per assembled "
        "site, 1/(U² T) capture and 2 T residence. Assume no budding "
        "while the shared coat is retained at this membrane."
    )
    site: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=association * site * adaptor * coat,
                 per_cycle=[move(1, site, bound), spend(1, adaptor), spend(1, coat)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, site), form(1, adaptor), form(1, coat)])


protein, held, bound = (
    cell.stock(cytosol, name, U) for name in ("free_clvs2", "clvs2_pi35p2", "clvs2_pi35p2_ap1_clathrin")
)
parts: tuple[Component, ...] = (
    Sec14Binding(inhibitor=protein, partner=bis, bound=held).named("clvs2_lipid"),
    CoatCapture(site=held, adaptor=adaptor, coat=lattice, bound=bound).named("clvs2_coat"),
    Access(pool=protein).named("clvs2_access"),
    Access(pool=held).named("clvs2_lipid_access"),
    synthesis(protein, 0 * U / T, source="Optional neuronal CLVS2 pulse."),
    degradation(protein, 0.05 / T, source="Borrow CLVS1 20 T idle lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (protein, held, bound)}
