"""Supply already kinase-active myristoylated FYN outside junctions.

Compare downstream CDH1 phosphorylation at equal contacts and different
ZDHHC21 activity. Count one newly acquired palmitate per delivered FYN.
Retain l10_nephrin turnover and l09_ptpn23 inactivation at junctions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l10_nephrin import fyn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FynTargeting(Component):
    source = (
        "Q8IVQ6 RHEA:36683. PMID 19956733 Fig 7 HEK293 palmitate "
        "incorporation and mouse follicle membrane localization support "
        "FYN as substrate. Assume one available acceptor suffices for "
        "targeting in the human junction scenario. No kinase activation "
        "by acylation. Borrow ZDHHC17 1/T unit-input transfer and 2 T "
        "mean transit. Ignore losses during transit and buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    palmitoylated: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    transfer = cycle(rate=activity * enzyme * precursor * donor,
                     per_cycle=[move(1, precursor, palmitoylated), move(1, donor, released)],
                     publish_extent=True)
    deliver = flow(source=palmitoylated, target=junction, rate=transit * palmitoylated, publish_total=True)


active = cell.stock(cytosol, "golgi_active_zdhhc21", U)
precursor = cell.stock(cytosol, "myristoylated_active_fyn", U)
modified = cell.stock(cytosol, "golgi_palmitoylated_fyn", U)
route = FynTargeting(enzyme=active, donor=acyl_c, released=coa, precursor=precursor,
                     palmitoylated=modified, junction=fyn)
supply = synthesis(active, 0 * U / T, source="Optional Golgi transferase pulse.")
loss = degradation(active, 0.05 / T, source="Borrow ZDHHC17 illustrative 20 T residence.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, precursor: 0 * U, modified: 0 * U}
