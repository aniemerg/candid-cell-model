"""PMID 27840026. Mammalian CRY2 acts with FBXL3 to select
pT58 MYC. Use the single-mark product of PP2A-B56α. Assume both
the resolved CLOCK cohort and the eligible phospho-CRY2 pulse can
act while bound to SCF. Only free co-adaptor complexes are eligible
for their own tagging. Track one MYC, one CRY2 and one ligase in each
ternary state. MYC commitment returns CRY2 still bound to SCF.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_cry2 import bound as clock
from runs.contributions.l09_b56a import mono, tagged
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_cry2 import bound3, nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CryRecruitment(PerRecognition):
    source = (
        "Use one accessible MYC per bound CRY2. Borrow FBXL3 "
        "encounter and transfer of 1/(U T), 2 T residence and one "
        "donor package, with no assumed advantage over FBXW7."
    )


first = cell.stock(nucleus, "scf_fbxl3_clock_cry2_myc", U)
second = cell.stock(nucleus, "scf_fbxl3_phospho_cry2_myc", U)
parts: tuple[Component, ...] = (
    Access(pool=mono).named("pt58_myc_access"),
    *(component for complexed, held, label in (
        (clock, first, "clock_cry2_myc"), (bound3, second, "phospho_cry2_myc"),
    ) for component in (
        CryRecruitment(ligase=complexed, client=mono, bound=held,
                       package=nuclear_donor, tagged=tagged).named(label),
        Access(pool=held).named(label + "_access"),
    )),
)
start: dict[Stock, Quantity] = {first: 0 * U, second: 0 * U}
