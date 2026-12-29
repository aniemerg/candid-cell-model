"""H2B-K34ub marks a nucleosome cohort for enhanced H3K79 methylation.

R03 Q9HCI7 row 697094 (IEA). Reconstitution in Mol Cell 2011
PII S1097276511003820 Fig 1C supports an active MSL1–MSL2 pair and
stimulation of DOT1L. Model a paired H2B/H3 site unit. The tag persists
after methyl transfer. Other H3 sites continue in their own inventories.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_spop import nuclear_donor, Tagging
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class K79Transfer(Component):
    source = (
        "Borrow the nuclear KMT2A 0.3 per U squared per T scale for "
        "DOT1L on tagged nucleosomes. Assume half that rate on untagged "
        "sites to test direction only. Resolve just the first methyl group."
    )
    enzyme: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    methyl: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    basal = parameter(0.15 / (U * U * T), nonnegative=True)
    stimulated = parameter(0.3 / (U * U * T), nonnegative=True)
    alone = cycle(rate=basal * enzyme * unmarked * donor,
                  per_cycle=[spend(1, unmarked), spend(1, donor), form(1, methyl), form(1, spent)])
    after_tag = cycle(rate=stimulated * enzyme * tagged * donor,
                      per_cycle=[spend(1, tagged), spend(1, donor), form(1, both), form(1, spent)])


msl = cell.stock(nucleus, "active_msl1_msl2", U)
dot = cell.stock(nucleus, "active_dot1l", U)
empty = cell.stock(nucleus, "unmodified_k34_k79_pair", U)
tagged = cell.stock(nucleus, "h2bk34ub_only", U)
methyl = cell.stock(nucleus, "h3k79me1_only", U)
both = cell.stock(nucleus, "h2bk34ub_h3k79me1", U)
writer = K79Transfer(enzyme=dot, unmarked=empty, tagged=tagged, methyl=methyl,
                     both=both, donor=sam, spent=sah)
parts: tuple[Component, ...] = (
    writer, Access(pool=empty).named("k34_k79_access"),
    Tagging(ligase=msl, donor=nuclear_donor, client=empty, tagged=tagged).named("write_k34"),
    Tagging(ligase=msl, donor=nuclear_donor, client=methyl, tagged=both).named("write_k34_after_k79"),
    *(synthesis(s, 0.05 * U / T, source="Assume replacement at 1 U.") for s in (msl, dot)),
    *(degradation(s, 0.05 / T, source="Borrow KMT2A 20 T lifetime.") for s in (msl, dot)),
)
# One site pair in the illustrative cohort. Tagged + both counts
# ubiquitin packages and methyl + both counts SAM spent on K79.
start: dict[Stock, Quantity] = {
    msl: 1 * U, dot: 1 * U, empty: 1 * U, tagged: 0 * U, methyl: 0 * U, both: 0 * U,
}
