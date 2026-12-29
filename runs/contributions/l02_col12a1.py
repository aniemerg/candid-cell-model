"""R-HSA-8944232 Q99715. PMC2199960 distinguishes GAG-bearing
large XII chains from small chains. Model separate homotrimer cohorts,
omitting mixed trimers. Borrow the splice dependence for human matrix.
Count one accessible linker site per selected large chain, without
assuming all native large chains are modified. Count none on small.

At equal total chains, switching isoforms changes XT-I/II demand even
with the same COPII use. Retain Golgi backbones for chain accounting.
Eligible serines mark sites on these backbones, not extra trimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_xylt2 import site
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXIIAssembly(ProcollagenHomotrimer):
    source = "R-HSA-8944232. Assume type III folding scale 1 U/T at 3 U of either isoform."


class TypeXIISites(Component):
    source = "PMC2199960. Assume 1 T Golgi presentation time and one site per long chain."
    cargo: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    exposure = parameter(1 / T, nonnegative=True)
    present = cycle(rate=exposure * cargo, per_cycle=[move(1, cargo, presented), form(3, acceptor)],
                    publish_extent=True)


def cohort(variant):
    return tuple(cell.stock(cytosol, "col12a1_" + variant + "_" + label, U)
                 for label in ("er_chain", "trimer", "loaded", "outbound", "golgi"))


large, small = cohort("large"), cohort("small")
presented = cell.stock(cytosol, "col12a1_large_presented", U)
parts: tuple[Component, ...] = (
    TypeXIISites(cargo=large[4], presented=presented, acceptor=site),
    *(part for variant, (chain, folded, loaded, outbound, golgi) in (("large", large), ("small", small))
      for part in (
          TypeXIIAssembly(chain=chain, trimer=folded).named("type_xii_assembly_" + variant),
          Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
                  arrived=golgi).named("type_xii_export_" + variant),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*large, *small, presented)}
