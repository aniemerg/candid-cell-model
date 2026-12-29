"""Q9BXS6. PMID 17618083 supports NuSAP microtubule binding
and APC/C–Cdh1-dependent degradation. During mitotic exit apply
l09_rnf157.exit_route to a finite accessible NuSAP pulse without
requiring the RNF157 phosphomark. Assume lattice contact masks
access until release and the first Ub prevents rebinding.

Compare free polymer and cyclin B processing with variable NuSAP.
Bound retains one lattice dimer. All five stages, bound, occupied
and products count once toward NuSAP. Count stage index in Ub,
four each on occupied and products, using the shared illustrative
one UBE2C plus three UBE2S transfer convention.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_rnf157 import exit_route
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleProtection(BAF45Binding):
    source = (
        "Assume one effective NuSAP contact per accessible spindle "
        "dimer. Borrow MAP4 1/(U T) capture and 2 T residence. "
        "Bundle size and simultaneous DNA contact unresolved."
    )


stages = tuple(cell.stock(cytosol, f"mitotic_nusap1_ub_{i}", U) for i in range(5))
bound = cell.stock(cytosol, "spindle_nusap1_contact", U)
occupied = cell.stock(cytosol, "proteasome_nusap1", U)
products = cell.stock(cytosol, "nusap1_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    SpindleProtection(scaffold=polymer, partner=stages[0], assembled=bound),
    Access(pool=stages[0]).named("nusap1_access"),
    *exit_route("nusap1", stages, occupied, products),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*stages, bound, occupied, products)}
