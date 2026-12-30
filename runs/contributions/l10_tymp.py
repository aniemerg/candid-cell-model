"""P19971 RHEA:16037. Native human hepatic TYMP, PMID 30849523:
reported constants for thymidine, phosphate, thymine and deoxyribose
1-P are 284, 5.8, 244 and 90 micromolar. At an assumed 100 micromolar/U
these become 2.84, 0.058, 2.44 and 0.9 U. Use them only as binding scales.
Count thymidine plus thymine with dTMP salvage and CNT3 entry. Count
phosphate in free Pi or sugar phosphate for the isolated reaction.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cnt3 import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ThymidineExchange(Component):
    source = (
        "Approximate reversible ternary complex formation with competing "
        "substrate pairs. Omit mixed complexes and thymine modulation. "
        "Assume equal limiting 1/T turnovers in both directions. This "
        "implies a provisional phosphorolysis equilibrium ratio of 13.3."
    )
    enzyme: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _t = nucleoside / (2.84 * U)
    _p = pi / (0.058 * U)
    _b = base / (2.44 * U)
    _s = sugar / (0.9 * U)
    _scale = turnover * enzyme / (1 + _t + _p + _t * _p + _b + _s + _b * _s)
    split = cycle(rate=_scale * _t * _p,
                  per_cycle=[move(1, nucleoside, base), move(1, pi, sugar)], publish_extent=True)
    combine = cycle(rate=_scale * _b * _s,
                    per_cycle=[move(1, base, nucleoside), move(1, sugar, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_tymp", U)
base = cell.stock(cytosol, "thymine", U)
sugar = cell.stock(cytosol, "deoxyribose_1_phosphate", U)
reaction = ThymidineExchange(enzyme=active, nucleoside=inside, pi=phosphate_c, base=base, sugar=sugar)
# TYMP forms a 2-chain enzyme. Mature TYMP counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
tymp_assembly = homomer(
    "TYMP", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.01 / T,
    source=("UniProtKB P19971 (TYMP), RHEA:16037. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    Access(pool=inside).named("cytosolic_thymidine_access"),
    reaction,
    synthesis(tymp_assembly.chain, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, base: 0 * U, sugar: 0 * U}


# TYMP delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "TYMP", tymp_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *tymp_assembly.parts)
start.update(tymp_assembly.start)
