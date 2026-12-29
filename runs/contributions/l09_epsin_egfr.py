"""R-HSA-8866279. PMID 11988742 and PMID 11919637 support
epsin ubiquitin recognition. Extrapolate to the EPN3 cohort and
assume plasma membrane EGFR carries a sufficient exposed tag.
Reuse AP2 recovered from prior patches. Compare access for GAK
and endophilin at matched coated pits and variable SPRY2.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l11_epn3 import coated
from runs.contributions.l11_gapvd1 import free
from runs.contributions.l12_spry2 import sorted_cargo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpsinSelection(Component):
    source = (
        "PMID 16903783. Assume one exchangeable AP2 unit per "
        "PI(4,5)P2:EPN3:clathrin and one EGFR cargo per pit site. "
        "Borrow EPN3 1 T unit association and 2 T residence for "
        "each step. Follow reversible recognition only. Exclude "
        "scission and retain the existing ubiquitin package."
    )
    pit: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=association * pit * adaptor,
                    per_cycle=[move(1, pit, competent), spend(1, adaptor)])
    detach = cycle(rate=off * competent,
                   per_cycle=[move(1, competent, pit), form(1, adaptor)])
    bind = cycle(rate=association * cargo * competent,
                 per_cycle=[move(1, competent, bound), spend(1, cargo)], publish_extent=True)
    release = cycle(rate=off * bound,
                    per_cycle=[move(1, bound, competent), form(1, cargo)])


competent = cell.stock(cytosol, "ap2_epn3_coated_pit", U)
bound = cell.stock(cytosol, "ap2_epn3_coated_pit_ub_egfr", U)
parts: tuple[Component, ...] = (
    EpsinSelection(pit=coated, adaptor=free, competent=competent, cargo=sorted_cargo, bound=bound),
    Access(pool=competent).named("ap2_epn3_access"),
)
# Both states hold one AP2, lipid, clathrin and EPN3. Only bound holds EGFR.
start: dict[Stock, Quantity] = {competent: 0 * U, bound: 0 * U}
