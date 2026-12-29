"""Split the existing inactive ACTB and ALDH2 clearance routes.

R-HSA-430028 and human exosome purification in PMC2910272 support
a cytoplasmic DIS3L-containing complex distinct from nuclear RRP6.
Treat SKI-mediated presentation as permissive with implicit work.
Assume one residual short cap per digested message and count body
equivalents without assigning base composition. No normal intact
transcript is accessible until the existing shortening step.

Replace the old inferred 25% short-cap yield with competing digestion.
At unit active enzyme and low RNA, match that fraction of each basal
clearance hazard. Higher RNA saturates the shared route. Compare
0.1 vs 1 U exosome at matched inactive inputs. Sum residual caps and
cytosolic DcpS hydrolysis extent against digested body equivalents.
Add both digestion extents to ordinary clearance when counting mRNA.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, proportional, reads_amount, reads_flow, share, spend
from runs.contributions import l05_dtd1 as products, l04_dcps as cyt, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytoplasmicExosome(Component):
    source = (
        "R-HSA-430028. Assume equal access and 1 U half-saturation "
        "like DcpS. Use 2/T mobilization limits above reference decay."
    )
    enzyme: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    caps: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    bodies: Stock = reads_amount(U)
    first: Flow = reads_flow(U / T)
    second: Flow = reads_flow(U / T)
    fraction = parameter(0.25, within=(0, 1))
    ceiling = parameter(2 / T, nonnegative=True)
    access_a = share(actb, capacity=ceiling * actb, grant=proportional)
    access_b = share(aldh2, capacity=ceiling * aldh2, grant=proportional)
    ordinary_a = control(target=first, replace=first.baseline * (1 - fraction))
    # l04_dcp2 now carries the remaining ALDH2 exit through LSM1-7.
    ordinary_b = control(target=second, replace=0 * second.baseline)
    _availability = fraction * enzyme / (1 * U + actb + aldh2)
    digest_a = cycle(
        rate=tr.actb_decay.clearance * actb * _availability,
        per_cycle=[spend(1, actb), form(1, caps), form(1, bodies)], publish_extent=True,
    )
    digest_b = cycle(
        rate=tr.aldh2_decay.clearance * aldh2 * _availability,
        per_cycle=[spend(1, aldh2), form(1, caps), form(1, bodies), form(12, amp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_dis3l_exosome", U)
bodies = cell.stock(cytosol, "dis3l_digested_bodies", U)
route = CytoplasmicExosome(enzyme=active, actb=tr.actb_inactive, aldh2=tr.aldh2_inactive,
                           amp=products.amp, caps=cyt.caps, bodies=bodies, first=tr.actb_decay.clear,
                           second=tr.aldh2_decay.clear)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Effective cytosolic exosome assembly for 1 U reference."),
    degradation(active, 0.1 / T, source="Borrow nuclear exosome 10 T turnover."),
)
start: dict[Stock, Quantity] = {active: 1 * U, bodies: 0 * U}
