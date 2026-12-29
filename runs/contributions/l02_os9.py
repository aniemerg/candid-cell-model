"""Two routes for a pulse of trimmed ER glycoproteins into shared ERAD.

R03 Q13438 row 402277 (IMP, PMID 18264092) links OS9 to ERAD. PMID
29706535 reports redundant promotion of glycoprotein degradation in human
cell lines lacking either or both lectins. Restrict this pulse to a common
glycan determinant. No claim of redundancy for nonglycosylated clients.
As in l09_erad, cytosol indexes the luminal face of the ER boundary.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l09_erad import presented
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LectinDelivery(Component):
    source = (
        "PMID 29706535. Count available glycan recognition sites before "
        "delivery to HRD1. Keep each lectin cohort stable over 4 T. Omit "
        "long-term stabilization of the dislocon. Assume equal capture rates "
        "at matched abundance and a 1 T delivery delay as in l09_erad."
    )
    client: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=association * client * free,
        per_cycle=[spend(1, client), spend(1, free), form(1, bound)],
    )
    deliver = cycle(
        rate=delivery * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, target)],
        publish_extent=True,
    )


class GlycanAccess(Component):
    source = "Assume up to two pool equivalents accessible per T, shared by demand."
    client: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(client, capacity=limit * client, grant=proportional)


client = cell.stock(cytosol, "er_trimmed_lectin_substrates", U)
os9 = cell.stock(cytosol, "er_os9_sites", U)
xtp3b = cell.stock(cytosol, "er_xtp3b_sites", U)
on_os9 = cell.stock(cytosol, "er_os9_client", U)
on_xtp3b = cell.stock(cytosol, "er_xtp3b_client", U)
first = LectinDelivery(client=client, free=os9, bound=on_os9, target=presented).named("os9_delivery")
second = LectinDelivery(client=client, free=xtp3b, bound=on_xtp3b, target=presented).named("xtp3b_delivery")
parts: tuple[Component, ...] = (
    GlycanAccess(client=client), first, second,
    # Nonglycosylated misfolded clients in l09_os9_nonglycan occupy the same
    # OS-9 sites as the capture above, so the pool needs one shared policy.
    GlycanAccess(client=os9).named("er_os9_sites_access"),
    # The C-terminal Hedgehog fragment of l11_hh_cterm_erad takes the same
    # XTP3-B sites as the capture above, so that pool needs one too.
    GlycanAccess(client=xtp3b).named("er_xtp3b_sites_access"),
)
# No added pulse by default. Compare 1 U tracer across single and combined
# lectin omissions. Client + both bound stocks + both delivery extents gives
# the starting pulse independently of subsequent proteasome competition.
start: dict[Stock, Quantity] = {
    client: 0 * U, os9: 0.5 * U, xtp3b: 0.5 * U, on_os9: 0 * U, on_xtp3b: 0 * U,
}
