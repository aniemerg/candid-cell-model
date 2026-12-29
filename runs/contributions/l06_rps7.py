"""P62081, human SSU processome PMID 34516797 and mature 40S PMID
23636399. Follow a pre-40S subset lacking both eS7 and eS27 into the
zinc-dependent route. Assume eS7 is captured first in this subset.

PMIDs 17310983 and 19683495 support human S7 binding and antagonism
of MDM2 and S7 itself as a ubiquitination substrate. Limit this branch
to free S7. Both MDM2 occupancy and donor commitment compete with p53
priming by l09_ube4b. Stop at tagged S7 without assigning its fate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l06_rps27 import waiting
from runs.contributions.l09_arf import mdm
from runs.contributions.l09_fem1a import Recognition
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class StructuralCapture(Component):
    source = (
        "Borrow eS27 capture at 1/T with 0.25 U free protein. One eS7 "
        "remains with the RNA. Assume no removal on the maturation path."
    )
    free: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(4 / (U * T), nonnegative=True)
    assemble = cycle(rate=capture * free * precursor,
                     per_cycle=[move(1, precursor, product), spend(1, free)],
                     publish_extent=True)


class S7Recognition(Recognition):
    source = (
        "Assume one S7 per MDM2 with reversible escape and one nuclear "
        "donor package per commitment. Borrow FEM1A rates. Track tagging "
        "instead of fitting free loss to total hepatocyte half-lives."
    )


free = cell.stock(nucleus, "available_rps7", U)
precursor = cell.stock(nucleus, "pre40s_lacking_rps7_rps27", U)
complexed = cell.stock(nucleus, "mdm2_rps7", U)
tagged = cell.stock(nucleus, "ubiquitinated_rps7", U)
parts: tuple[Component, ...] = (
    StructuralCapture(free=free, precursor=precursor, product=waiting),
    S7Recognition(free=mdm, client=free, complexed=complexed, donor=nuclear_donor, tagged=tagged),
    Access(pool=free).named("rps7_access"),
    Access(pool=complexed).named("mdm2_rps7_access"),
    synthesis(free, 0 * U / T, source="Conditional nucleolar S7 delivery during a short pulse."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, precursor, complexed, tagged)}
