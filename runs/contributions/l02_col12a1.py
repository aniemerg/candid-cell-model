"""R-HSA-8944232 Q99715. PMC2199960 distinguishes GAG-bearing
large XII chains from small chains. PMID 7642694 reports heterotrimers in
embryonic material. Allow mixed assembly in coexpressing cells. Borrow the splice dependence for human matrix.
Count one accessible linker site per selected large chain, without
assuming all native large chains are modified. Count none on small.

At equal total chains, switching isoforms changes XT-I/II demand even
with the same COPII use. Retain Golgi backbones for chain accounting.
Eligible serines mark sites on these backbones, not extra trimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from cellmodel import spend
from runs.contributions.l09_turnover import Access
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


class MixedTypeXII(Component):
    source = (
        "CPX-1753, PMID 7642694. Assume random chain selection. Three "
        "placements per mixed stoichiometry give 3/27 per U² T, so "
        "summed assembly before allocation scales as (large+small)^3/27. "
        "Reuse pure large 1 T presentation, one site per long arm."
    )
    long: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    lls: Stock = reads_amount(U)
    ssl: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    k = parameter((3 / 27) / (U * U * T), nonnegative=True)
    expose = parameter(1 / T, nonnegative=True)
    two_long = cycle(rate=k * long * long * short,
                     per_cycle=[spend(2, long), spend(1, short), form(1, lls)], publish_extent=True)
    one_long = cycle(rate=k * short * short * long,
                     per_cycle=[spend(2, short), spend(1, long), form(1, ssl)], publish_extent=True)
    two_sites = cycle(rate=expose * two, per_cycle=[move(1, two, paired), form(2, acceptor)])
    one_site = cycle(rate=expose * one, per_cycle=[move(1, one, single), form(1, acceptor)])


def cohort(variant):
    return tuple(cell.stock(cytosol, "col12a1_" + variant + "_" + label, U)
                 for label in ("er_chain", "trimer", "loaded", "outbound", "golgi"))


large, small = cohort("large"), cohort("small")
presented = cell.stock(cytosol, "col12a1_large_presented", U)
lls, ssl = (tuple(cell.stock(cytosol, "col12a1_" + variant + "_" + label, U)
                  for label in ("trimer", "loaded", "outbound", "golgi", "presented"))
            for variant in ("lls", "ssl"))
parts: tuple[Component, ...] = (
    Access(pool=large[0]).named("col12a1_long_choice"),
    Access(pool=small[0]).named("col12a1_short_choice"),
    MixedTypeXII(long=large[0], short=small[0], lls=lls[0], ssl=ssl[0],
                 two=lls[3], one=ssl[3], paired=lls[4], single=ssl[4], acceptor=site),
    *(Budding(cargo=x[0], capacity=free, loaded=x[1], outbound=x[2], arrived=x[3])
      .named("type_xii_export_" + name) for name, x in (("lls", lls), ("ssl", ssl))),
    TypeXIISites(cargo=large[4], presented=presented, acceptor=site),
    *(part for variant, (chain, folded, loaded, outbound, golgi) in (("large", large), ("small", small))
      for part in (
          TypeXIIAssembly(chain=chain, trimer=folded).named("type_xii_assembly_" + variant),
          Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
                  arrived=golgi).named("type_xii_export_" + variant),
      )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*large, *small, *lls, *ssl, presented)}
