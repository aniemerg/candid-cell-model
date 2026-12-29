"""Route a four-mark glycine tRNA cohort into GARS1 charging.

R-HSA-6785438, PMID 22995836 and PMID 23604283. Represent nuclear
NSUN2 sites C40, C48, C49 and C50 by occupancy count. Assume equal
per-site accessibility, independent of sequence of addition. Select
the fully marked branch for export, without inferring a universal
export requirement or charging penalty for missing methyl groups.

Supply additional bare tRNA at fixed Leu precursor, glycine and SAM.
Compare NSUN2 methyl donor demand and glycine left for GART. Count
tRNA once across all forms. The sum of methylation extents equals
occupancy-weighted RNA including four marks per exported molecule.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l05_nsun2 import active
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_pat1 import ProlineCharging
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MultisiteTransfer(Component):
    source = (
        "Use l05_nsun2's low-occupancy 1/T per available site at unit "
        "enzyme and 4 U SAM. Each encounter consumes one SAM. Assume "
        "1 T nuclear export time as for ligated leucine tRNA."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    zero: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    _rate = activity * enzyme * donor
    first = cycle(rate=4 * _rate * zero, per_cycle=[move(1, zero, one), move(1, donor, spent)], publish_extent=True)
    second = cycle(rate=3 * _rate * one, per_cycle=[move(1, one, two), move(1, donor, spent)], publish_extent=True)
    third = cycle(rate=2 * _rate * two, per_cycle=[move(1, two, three), move(1, donor, spent)], publish_extent=True)
    fourth = cycle(rate=_rate * three, per_cycle=[move(1, three, four), move(1, donor, spent)], publish_extent=True)
    export = flow(source=four, target=free, rate=transit * four, publish_total=True)


class GlycineCharging(ProlineCharging):
    source = "Human GARS1 EC 6.1.1.14, cytosolic sites. Borrow EPRS1 low-load scaling and ATP accounting."


states = tuple(cell.stock(nucleus, f"gly_trna_m5c_count_{i}", U) for i in range(5))
free = cell.stock(cytosol, "free_trna_gly", U)
charged = cell.stock(cytosol, "charged_trna_gly", U)
gars = cell.stock(cytosol, "active_gars1", U)
editing = MultisiteTransfer(enzyme=active, donor=sam, spent=sah, zero=states[0], one=states[1],
                            two=states[2], three=states[3], four=states[4], free=free)
charging = GlycineCharging(ligase=gars, free=glycine, empty=free, charged=charged, atp=atp_c,
                          released=amp, phosphate=ppi)
supply = synthesis(gars, 0.025 * U / T, source="Borrow LARS1 arrival at 0.5 U active sites.")
loss = degradation(gars, 0.05 / T, source="Borrow LARS1 20 T lifetime.")
parts: tuple[Component, ...] = (editing, charging, supply, loss)
start: dict[Stock, Quantity] = {**{s: 0 * U for s in states}, free: 0 * U, charged: 0 * U, gars: 0.5 * U}
