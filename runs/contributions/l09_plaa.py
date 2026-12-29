"""Does local recruitment of VCP reduce service elsewhere?

CPX-8129 (ECO:0000353), 3EBB and PMC2804184 locate PLAA PUL binding
at the VCP C terminus. This does not imply direct displacement of the
N-terminal UFD1–NPL4 machinery. Track only PLAA sites that physically
retain motors away from the other modeled clients. Set recruitment to
zero for the null case of no spatial competition.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_vcp import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PLAARecruitment(Component):
    source = (
        "PMC2804184 Fig S1 reports Kd 5 micromolar for recombinant PUL "
        "and a p97 terminal peptide. Use a reversible interaction with "
        "synthetic Kd 1 U and mean 1 T retention. No mapping from peptide "
        "affinity to whole hexamer concentration. A site accepts one "
        "hexamer, leaving PLAA multiplicity (0) unresolved. Binding alone "
        "does not debit ATP or imply unfolding."
    )
    motor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    localize = cycle(
        rate=recruitment * motor * site,
        per_cycle=[spend(1, motor), spend(1, site), form(1, retained)],
    )
    leave = cycle(
        rate=dissociation * retained,
        per_cycle=[spend(1, retained), form(1, site), form(1, motor)],
        publish_extent=True,
    )


site = cell.stock(cytosol, "available_plaa_sites", U)
retained = cell.stock(cytosol, "plaa_retained_vcp", U)
binding = PLAARecruitment(motor=motor, site=site, retained=retained)
parts: tuple[Component, ...] = (binding,)
# Optional site pulse. Retained motors join l09_pp1.engaged in the VCP
# balance. Only the common idle pool undergoes basal turnover in l09_vcp.
start: dict[Stock, Quantity] = {site: 0 * U, retained: 0 * U}
