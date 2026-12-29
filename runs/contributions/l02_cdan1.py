"""PMID 22407294, cytosolic sequestration in human cells.
doi:10.1038/s41467-025-57950-z human SEC-MALS and structural work
support three ASF1A per CDAN1 dimer and histone mimicry. Resolve the
histone-free cohort only. Transfer site compatibility to ASF1B
(UniProt Q8IWY9), without assuming evidence for mixed occupancy
on a particular dimer. Ignore separate histone-bearing associations.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_ipo4 import asf as b
from runs.contributions.l02_ipo4_asf1a import asf as a
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CodaninRetention(MatrixContact):
    source = (
        "Stable dimer pulse measured as available site equivalents. "
        "Assume independent sites with equal 1/(U T) encounters as "
        "for H3.1-H4 loading and 2 T reversible retention."
    )


sites, held_a, held_b = states = tuple(cell.stock(cytosol, label, U) for label in (
    "cdan1_dimer_sites", "cdan1_site_asf1a", "cdan1_site_asf1b",
))
parts: tuple[Component, ...] = (
    Access(pool=sites).named("cdan1_site_access"),
    Access(pool=a).named("cdan1_asf1a_partition"),
    Access(pool=b).named("cdan1_asf1b_partition"),
    CodaninRetention(receptor=sites, matrix=a, bound=held_a).named("codanin_a"),
    CodaninRetention(receptor=sites, matrix=b, bound=held_b).named("codanin_b"),
)
# At fixed H3.1-H4 and IPO4 compare nuclear CAF-1 delivery across
# site pulses. Sites + held_a + held_b remains three times dimer input.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
