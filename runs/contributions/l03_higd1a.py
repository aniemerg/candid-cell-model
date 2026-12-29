"""Q9Y241 PMID 32375044. Human HIGD1A clusters with COX4I1
and COX5A. Test reversible protection of one pair from the two
orphan protease pathways as a hypothesis. No direct effect on
oxidase activity, obligatory assembly role or HIGD2A substitution.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_cox5a import free
from runs.contributions.l03_timm23_sort import inserted
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class AccessoryProtection(Component):
    source = (
        "Use one matrix-facing contact per subunit with capture "
        "at the CO1 reservation scale of 1 T at unit partners. "
        "Assume 2 T residence before both chains are released for "
        "assembly. Do not infer a physical trimer stoichiometry."
    )
    factor: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    fifth: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=on * factor * fourth * fifth,
                 per_cycle=[move(1, factor, held), spend(1, fourth), spend(1, fifth)])
    release = cycle(rate=off * held,
                    per_cycle=[move(1, held, factor), form(1, fourth), form(1, fifth)],
                    publish_extent=True)


factor = cell.stock(matrix, "membrane_higd1a", U)
held = cell.stock(matrix, "higd1a_cox4i1_cox5a", U)
# Use mean of primary hepatocyte half-lives in hours, PMID
# 29449567 Data 2 row 2001, as free proxy with local 10 min/T.
loss = 0.693147 / (((47.789 + 45.263) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    AccessoryProtection(factor=factor, fourth=inserted, fifth=free, held=held),
    Access(pool=factor).named("higd1a_access"),
    degradation(factor, loss, source="Short pulse of inserted HIGD1A."),
)
# Delay CO1 and compare YME1L1 and AFG3L2 occupancy at fixed
# subunit inputs. Held counts once for each imported chain and
# keeps COX5A out of heme reservation until release.
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U}
