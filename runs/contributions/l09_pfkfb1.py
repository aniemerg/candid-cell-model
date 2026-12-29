"""P16118 RHEA:17289. PMC1133864 summarizes rat liver isoenzyme
data supporting higher apparent fructose-6-P Km and increased
phosphatase activity after PKA phosphorylation. Apply only to an
optional liver-type cytosolic cohort, distinct from muscle isoforms.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_pfkfb4 import f26bp, f6p, atp_c, adp_c, phosphate_c
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HepaticSwitch(Component):
    source = (
        "Borrow l09_pfkfb2 0.57 U sugar and 0.051 U regulator scales "
        "and 1/T catalytic maxima. Assume fourfold Km increase and "
        "twofold phosphatase gain. Count one mark per active subunit, "
        "1 T modification at unit PKA and ATP, 2 T mean persistence "
        "from phosphatase activity without xylulose 5-phosphate. The "
        "PP2A part that follows that sugar is in l10_pfkfb1_pp2a. "
        "Protons and water buffered."
    )
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    forward = parameter(1 / T, nonnegative=True)
    reverse = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * basal * atp,
                 per_cycle=[move(1, basal, marked), move(1, atp, adp)])
    reset = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, basal), form(1, pi)])
    _occupied = basal * sugar / (0.57 * U + sugar) + marked * sugar / (2.28 * U + sugar)
    make = cycle(rate=forward * _occupied * atp / (1 * U + atp),
                 per_cycle=[move(1, sugar, regulator), move(1, atp, adp)])
    hydrolyze = cycle(rate=reverse * (basal + 2 * marked) * regulator / (0.051 * U + regulator),
                      per_cycle=[move(1, regulator, sugar), form(1, pi)])


basal = cell.stock(cytosol, "hepatic_pfkfb1", U)
marked = cell.stock(cytosol, "pka_phosphorylated_pfkfb1", U)
parts: tuple[Component, ...] = (
    HepaticSwitch(kinase=pka, basal=basal, marked=marked, sugar=f6p, regulator=f26bp,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=basal).named("pfkfb1_access"),
    Access(pool=marked).named("pka_pfkfb1_access"),
    synthesis(basal, 0 * U / T, source="Closed liver isoform pulse."),
    degradation(basal, 0.05 / T, source="Borrow PFKFB2 lifetime, marked form transiently protected."),
)
start: dict[Stock, Quantity] = {basal: 0 * U, marked: 0 * U}
