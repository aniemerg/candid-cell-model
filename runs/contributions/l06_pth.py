"""Compare PTH and WNT inputs at matched surface LRP6. Count PTH1R
and ligand throughout all occupied states, with LRP6 retained from
association onward and Axin retained only after phosphorylation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_dkk1 import receptor
from runs.contributions.l03_pkig import active
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HormoneRecruitment(Component):
    source = (
        "OmniPath P01270-O75581 (review PMID 19884009), primary PMID "
        "18981475: PTH-bound PTH1R associates with LRP6, followed by "
        "LRP6 phosphorylation and Axin recruitment. PTH is extracellular. "
        "Condition one effective phosphorylation on available active PKA "
        "without asserting direct catalysis or a specific phosphosite. "
        "Supply upstream cAMP separately. Assume a closed surface pulse, "
        "1 T encounters at unit inputs and 2/T shared Axin access. "
        "No Wnt-specific second modification or downstream cell fate."
    )
    hormone: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    lrp: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * hormone * free,
                 per_cycle=[move(1, free, occupied), spend(1, hormone)])
    detach = cycle(rate=release * occupied, per_cycle=[move(1, occupied, free), form(1, hormone)])
    recruit = cycle(rate=binding * occupied * lrp,
                    per_cycle=[move(1, occupied, ternary), spend(1, lrp)])
    prime = cycle(rate=activity * kinase * ternary * donor,
                  per_cycle=[move(1, ternary, modified), move(1, donor, spent)], publish_extent=True)
    retain = cycle(rate=binding * modified * scaffold,
                   per_cycle=[move(1, modified, retained), spend(1, scaffold)], publish_extent=True)


outside, free, occupied, ternary, modified, retained = (
    cell.stock(cytosol, name, U) for name in (
        "external_pth", "surface_pth1r", "pth_pth1r", "pth_pth1r_lrp6",
        "pth_pth1r_phospho_lrp6", "pth_pth1r_phospho_lrp6_axin",
    )
)
signal = HormoneRecruitment(hormone=outside, free=free, occupied=occupied, lrp=receptor,
                            ternary=ternary, kinase=active, modified=modified, scaffold=axin,
                            retained=retained, donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (signal,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (outside, free, occupied, ternary, modified, retained)}
