"""Human-GEM 2.2 MAR04582, RHEA:13204. UniProt P50440 assigns
isoform 2 to cytoplasm. Separate from IMS-facing isoform 1 in l03_gatm.
Conditional on active cytosolic dimers, counting sites. Borrow apparent
2.5 mM constants from purified human kidney GATM (PMID 3800397) with
the same illustrative 1 mM/U mapping. Assume symmetric reverse kinetics
and unit equilibrium quotient pending isoform-specific measurements.
Each net transfer preserves Arg + Orn and Gly + GAA before GAMT drains
GAA toward creatine. Reverse consumes the ornithine pool used by ORC1.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l03_gatm import gaa
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_arg1 import arginine, ornithine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicTransfer(Component):
    source = "Borrow 1/T saturation from l03_gatm with shared occupancy for both directions."
    sites: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(2.5 * U, nonnegative=True)
    _den = arg * gly + orn * product + km * (arg + gly + orn + product) + 0.000001 * U * U
    forward = cycle(rate=turnover * sites * arg * gly / _den,
                    per_cycle=[spend(1, arg), spend(1, gly), form(1, orn), form(1, product)],
                    publish_extent=True)
    reverse = cycle(rate=turnover * sites * orn * product / _den,
                    per_cycle=[spend(1, orn), spend(1, product), form(1, arg), form(1, gly)],
                    publish_extent=True)


active = cell.stock(cytosol, "gatm_isoform2_sites", U)
reaction = CytosolicTransfer(sites=active, arg=arginine, gly=glycine, orn=ornithine, product=gaa)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=gaa).named('guanidinoacetate_access'),
    synthesis(active, 0 * U / T, source="Optional cytosolic isoform pulse, endogenous expression unknown."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
