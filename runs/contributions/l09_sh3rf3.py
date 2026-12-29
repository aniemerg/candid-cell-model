"""Nuclear SH3RF3 is both the enzyme and its own tracked client.

R03 Q8TEJ3 IMP 570849 and 570853, nucleoplasm IDA 570854. PMID
20696164 supports RING-dependent activity. PAK2 and Rac1 interactions
alone do not establish either as a ubiquitination substrate. Track the
first tagging event per protein. A tag is not a proteasome commitment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_spop import nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SelfTagging(Component):
    source = (
        "GO:0051865. Use effective intramolecular tagging at 1/T with "
        "unit donor. Cis versus trans unresolved. Keep the ligase molecule "
        "in its modified state. Assume the same basal turnover in both "
        "states pending evidence on the tag's effect on lifetime."
    )
    untagged: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    modify = cycle(
        rate=transfer * untagged * donor,
        per_cycle=[spend(1, untagged), spend(1, donor), form(1, tagged)],
        publish_extent=True,
    )


free = cell.stock(nucleus, "unmodified_sh3rf3", U)
tagged = cell.stock(nucleus, "self_tagged_sh3rf3", U)
tagging = SelfTagging(untagged=free, tagged=tagged, donor=nuclear_donor)
supply = synthesis(free, 0 * U / T, source="Optional preformed cohort, synthesis off during pulse.")
basal = degradation(free, 0.1 / T, source="Borrow RNF6 synthetic 10 T lifetime.")
retire = degradation(tagged, 0.1 / T, source="Matched turnover removes the attached tag too.")
parts: tuple[Component, ...] = (
    tagging, supply, basal, retire, Access(pool=free).named("sh3rf3_access"),
)
# Compare the tagged fraction of remaining protein with and without
# a competing nuclear pulse. Undefined when no SH3RF3 remains.
start: dict[Stock, Quantity] = {free: 0 * U, tagged: 0 * U}
