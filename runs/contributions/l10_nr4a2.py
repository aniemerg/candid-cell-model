"""Reactome R-HSA-4755526, human inference from mouse NR4A2.

Track four UBC9 transfers over Lys558 and Lys577. Follow homogeneous
SUMO2 or SUMO3 cohorts, with two modifications then two extensions
as an illustrative ordering. Mixed chains are unresolved. Beginning
modification sequesters free NR4A2 from SLC6A3 promoter capture.
Only the completed monomer recruits CoREST, represented by available
RCOR1-HDAC2. This tests competition for the shared complex without
assigning a specific repressed promoter or constitutive neuronal effect.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_corest import corest
from runs.contributions.l07_nr4a2 import nr4a2
from runs.contributions.l09_arf import free
from runs.contributions.l09_pias4 import VhlSumoylation, active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_sumo2 import charged as two
from runs.contributions.l10_sumo3 import charged as three
from runs.nuclear_inventory import cell, nucleus


class NurrTransfer(VhlSumoylation):
    source = (
        "R-HSA-4755526. Borrow PIAS4-VHL 1/T hazard at unit enzyme "
        "and donor for each encounter. Upstream charging owns ATP. "
        "One free UBC9 returned per SUMO. No chain editing in this pulse."
    )


class NurrRecruitment(Component):
    source = (
        "Assume one CoREST per fully modified receptor with binding "
        "10/(U T) and release 0.5/T as for RCOR3 docking. Count occupied "
        "as four SUMO, one receptor and one protected CoREST."
    )
    tagged: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    on_rate = parameter(10 / (U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=on_rate * tagged * partner,
                    per_cycle=[move(1, tagged, occupied), spend(1, partner)], publish_extent=True)
    release = cycle(rate=off_rate * occupied,
                    per_cycle=[move(1, occupied, tagged), form(1, partner)])


parts: tuple[Component, ...] = (
    Access(pool=nr4a2).named("nr4a2_access"),
    Access(pool=three).named("sumo3_ubc9_access"),
)
start: dict[Stock, Quantity] = {}
for label, donor in (("nr4a2_sumo2", two), ("nr4a2_sumo3", three)):
    previous = nr4a2
    for count in range(1, 5):
        stage = cell.stock(nucleus, f"{label}_{count}", U)
        start[stage] = 0 * U
        parts += (NurrTransfer(ligase=active, donor=donor, discharged=free, client=previous,
                               modified=stage).named(f"{label}_transfer_{count}"),)
        previous = stage
    bound = cell.stock(nucleus, f"{label}_corest", U)
    start[bound] = 0 * U
    parts += (NurrRecruitment(tagged=previous, partner=corest, occupied=bound).named(label + "_dock"),)
