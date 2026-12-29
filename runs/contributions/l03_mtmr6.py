"""Q9Y217 rows 766112 and 766115. The MTMR6/MTMR9 complex increased
PI5P in cells (https://pmc.ncbi.nlm.nih.gov/articles/PMC3386095/).
Track that product rather than removing both phosphates. Assume access
to one exposed PI3P equivalent per unbound late endosomal SPG11 patch,
with PIKfyve supplying PI(3,5)P2. Recruitment to this particular patch
and relative substrate use here are hypotheses. Buffer water.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_spg11 import patch
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalLipidConversion(Component):
    source = (
        "Q9Y217 766095 also supports direct removal from PI3P. Assume "
        "both routes with greater activity toward bisphosphate in the "
        "complex. Synthetic 1 T preferred turnover at unit pools, with "
        "2/T access shared proportionally with SPG11."
    )
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(mono, capacity=limit * mono, grant=proportional)
    addition = parameter(1 / (U * U * T), nonnegative=True)
    primary = parameter(1 / (U * T), nonnegative=True)
    secondary = parameter(0.2 / (U * T), nonnegative=True)
    add = cycle(rate=addition * kinase * mono * atp,
                per_cycle=[spend(1, mono), spend(1, atp), form(1, bis), form(1, adp)])
    remove = cycle(rate=primary * phosphatase * bis,
                   per_cycle=[spend(1, bis), form(1, five), form(1, pi)], publish_extent=True)
    direct = cycle(rate=secondary * phosphatase * mono,
                   per_cycle=[spend(1, mono), form(1, plain), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "endosomal_mtmr6_mtmr9", U)
kinase = cell.stock(cytosol, "endosomal_pikfyve", U)
bis = cell.stock(cytosol, "late_endosomal_pi35p2", U)
five = cell.stock(cytosol, "late_endosomal_pi5p", U)
plain = cell.stock(cytosol, "late_endosomal_pi", U)
route = EndosomalLipidConversion(kinase=kinase, phosphatase=active, mono=patch, bis=bis, five=five,
                                 plain=plain, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (route, *(
    part for enzyme in (active, kinase) for part in (
        synthesis(enzyme, 0.05 * U / T, source="Assume balanced arrival of competent enzyme."),
        degradation(enzyme, 0.05 / T, source="Borrow illustrative 20 T lipid enzyme lifetime."),
    )
))
# Count only derivatives of the existing optional PI3P pulse.
start: dict[Stock, Quantity] = {active: 1 * U, kinase: 1 * U, bis: 0 * U, five: 0 * U, plain: 0 * U}
