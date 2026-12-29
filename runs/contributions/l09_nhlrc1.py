"""Conditional PTG turnover at the cytosolic face of the ER.

Q6VVB1. PMC3154284 supports laforin-malin dependent PTG loss in
HEK293 cells. PMID 9045612 supports PTG interactions with PP1 and
glycogen synthase in mammalian systems. Assume a mobile granule PTG
cohort can encounter ER-associated malin while free. Compare GYS1
extension and R3E recruitment at equal PTG input. Bound PTG holds
one PPP1CA. Count tagged, occupied and processed PTG in its balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_shoc2 import ppp1ca
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_spop import Tagging
from runs.contributions import l09_turnover as p
from runs.contributions.l10_ampk import inhibited
from runs.contributions.l10_glycogen import complex_gys1
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PTGRecruitment(Component):
    source = (
        "Borrow l05_ppp1r3e unit scales for assembly, release and PP1 "
        "chemistry. Assume one inhibitory phosphate per synthase complex "
        "as in l10_ampk and equivalent accessibility across kinases. "
        "Water buffered."
    )
    regulator: Stock = reads_amount(U)
    pp1: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * regulator * pp1,
                    per_cycle=[spend(1, regulator), spend(1, pp1), form(1, active)])
    detach = cycle(rate=release * active,
                   per_cycle=[spend(1, active), form(1, pp1), form(1, regulator)])
    reset = cycle(rate=turnover * active * target,
                  per_cycle=[move(1, target, product), form(1, pi)], publish_extent=True)


ligase = cell.stock(cytosol, "er_active_malin_laforin", U)
ptg = cell.stock(cytosol, "granule_ppp1r3c", U)
bound = cell.stock(cytosol, "ppp1ca_ptg", U)
tagged = cell.stock(cytosol, "malin_tagged_ptg", U)
occupied = cell.stock(cytosol, "proteasome_ptg", U)
products = cell.stock(cytosol, "ptg_peptide_equivalents", U)
reset = PTGRecruitment(regulator=ptg, pp1=ppp1ca, active=bound, target=inhibited,
                       product=complex_gys1, pi=phosphate_c)
tag = Tagging(ligase=ligase, donor=donor, client=ptg, tagged=tagged).named("tag_ptg")
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_ptg")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_ptg")
parts: tuple[Component, ...] = (
    reset, tag, delivery, processing, p.Access(pool=ptg).named("ptg_access"),
    p.Access(pool=inhibited).named("inhibited_gys1_access"),
    synthesis(ligase, 0.05 * U / T, source="Assume assembly maintains 0.5 U ligase."),
    degradation(ligase, 0.1 / T, source="Borrow 10 T FEM1A lifetime."),
)
start: dict[Stock, Quantity] = {
    ligase: 0.5 * U, ptg: 0 * U, bound: 0 * U, tagged: 0 * U, occupied: 0 * U, products: 0 * U,
}
