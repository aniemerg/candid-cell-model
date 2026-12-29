"""Q9UBU6. PMID 28827405 identifies FAM8A1 and Herp
association with human HRD1. Use a conditional membrane cohort
with HERPUD1 available. Model FAM8A1-assisted docking only.
No obligatory dependence or substrate specificity inferred. Count
one resident HRD1–SEL1L in each bound state. Test competition
for DERL2 access while allowing processing of already presented
cargo. Hepatocyte 190000 copies (PMID 35579278) do not specify
assembly occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_erad import Commitment, active, presented, extracted
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HrdOrganization(InhibitorBinding):
    source = (
        "Assume sequential FAM8A1 and HERPUD1 recruitment with "
        "one docking equivalent each. Borrow 1/(U T) capture and "
        "2 T residence from DERL2. No new HRD1 supply. Return "
        "to the original complex before turnover or lectin loading."
    )


class OrganizedCommitment(Commitment):
    source = (
        "Retain l09_erad 1/(U T) pooled commitment and extraction "
        "with buffered ATP and Ub in the HERP-associated assembly. "
        "Assume the intermediate is temporarily unavailable."
    )


fam8, herp, partial, complete = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_fam8a1", "er_herpud1", "hrd1_sel1l_fam8a1", "hrd1_sel1l_fam8a1_herpud1",
    )
)
parts: tuple[Component, ...] = (
    HrdOrganization(inhibitor=active, partner=fam8, bound=partial).named("hrd1_fam8a1"),
    HrdOrganization(inhibitor=partial, partner=herp, bound=complete).named("hrd1_herpud1"),
    Access(pool=partial).named("hrd1_fam8a1_access"),
    OrganizedCommitment(active=complete, presented=presented, extracted=extracted),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
