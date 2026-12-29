"""P47989 RHEA:16669, PMID 8670112. PMID 32789757 distinguishes
NAD-dependent XDH from its oxidase form. Follow only cytosolic
cofactor-loaded XDH. Hypoxanthine competes with xanthine from GDA
and can also regenerate inosine via PNP. Count each purine ring once
through urate and include URAT1 import separately. Two NADH per
hypoxanthine reaching urate and one per incoming xanthine.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_ada2 import base
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_gda import xanthine
from runs.contributions.l11_urat1 import urate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PurineOxidation(Component):
    source = (
        "Assume 1 U competition scales for both bases and 1 U NAD "
        "half-saturation. Use common 1/T turnover as in the dilute PNP "
        "reference at unit inputs. Buffer water and protons."
    )
    enzyme: Stock = reads_amount(U)
    hypo: Stock = reads_amount(U)
    xan: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * enzyme * oxidized / (1 * U + oxidized) / (1 * U + hypo + xan)
    first = cycle(rate=_scale * hypo,
                  per_cycle=[move(1, hypo, xan), move(1, oxidized, reduced)], publish_extent=True)
    second = cycle(rate=_scale * xan,
                   per_cycle=[move(1, xan, product), move(1, oxidized, reduced)], publish_extent=True)


active = cell.stock(cytosol, "active_xdh", U)
reaction = PurineOxidation(enzyme=active, hypo=base, xan=xanthine, product=urate, oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=base).named("hypoxanthine_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }
