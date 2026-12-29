"""O95429. Can cytosolic retention alone delay Parkin recruitment?

PMID 24270810 reports BAG4 association with Parkin and opposition
to mitochondrial recruitment. Test an effective reversible complex
without presuming direct contact, assigning a folding transition,
or extending the phenotype to a catalytic block. Shared soluble
Parkin becomes available to phosphoubiquitin and charged E2 only
after release. No association with mitochondrial phospho-Parkin.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l03_pink1_ub import parkin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ParkinRetention(ProteoglycanRetention):
    source = (
        "One accessible BAG4 per soluble Parkin. Assume 1/(U T) "
        "capture and 2 T residence for comparison with competing "
        "phosphoubiquitin recruitment. No measured affinity implied."
    )


helper = cell.stock(cytosol, "free_bag4", U)
bound = cell.stock(cytosol, "bag4_parkin", U)
parts: tuple[Component, ...] = (
    Access(pool=helper).named("bag4_access"),
    ParkinRetention(core=helper, partner=parkin, bound=bound, off=0.5 / T),
    synthesis(helper, 0 * U / T, source="Optional cytosolic BAG4 pulse."),
    degradation(helper, 0.05 / T, source="Assume free helper lifetime as for DNAJB2."),
)
# Compare soluble E2 capture and mitochondrial Parkin activation at
# fixed Parkin supply across BAG4 inputs. Bound holds one of each.
start: dict[Stock, Quantity] = {helper: 0 * U, bound: 0 * U}
