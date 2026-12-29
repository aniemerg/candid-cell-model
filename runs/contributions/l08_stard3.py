"""MAR05046 RHEA:39750. PMID 12070139 supports MLN64-dependent
lysosomal sterol mobilization in a steroidogenic context. Assume
the VAPB-free late STARD3 cohort can contact lysosomes and the
outer mitochondrial membrane during its existing short pulse.
No claim that S209 phosphorylation is required for this branch.
Use only free lysosomal cholesterol, excluding NPC and LYCHOS
complexes. Resolve a local outer membrane patch separate from the
rapid ER supply assumed in l03_star.

Vary VAPB at fixed STARD3 input and compare LYCHOS occupancy and
CYP11A1 pregnenolone production. Track sterol from lysosome through
outer and inner membranes, then C21 steroid plus C6 fragment.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_vapb import donor
from runs.contributions.l03_star import star, inside
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_msr1 import sterol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SterolRelay(Component):
    source = (
        "Assume equal accessible membrane capacities, dilute sterol "
        "and symmetric 0.2/T transfer at unit STARD3 as for OSBP. "
        "Use existing STAR at its 1/T unit-input scale, omitting "
        "saturation for both outer membrane supplies."
    )
    free: Stock = reads_amount(U)
    lys: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    shuttle: Stock = reads_amount(U)
    contact = parameter(0.2 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=lys, target=outer, rate=contact * free * lys, publish_total=True)
    return_sterol = flow(source=outer, target=lys, rate=contact * free * outer, publish_total=True)
    enter = flow(source=outer, target=inner, rate=transit * shuttle * outer, publish_total=True)


patch = cell.stock(cytosol, "lysosome_contact_omm_cholesterol", U)
parts: tuple[Component, ...] = (
    SterolRelay(free=donor, lys=sterol, outer=patch, inner=inside, shuttle=star),
    Access(pool=patch).named("omm_contact_cholesterol_access"),
)
start: dict[Stock, Quantity] = {patch: 0 * U}
