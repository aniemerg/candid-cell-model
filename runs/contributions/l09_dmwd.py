"""Q09019. PMID 33844468 cellular localization and enzymatic assays
support alternative USP12 activation by DMWD and WDR20. PMID 25216524
reports direct PHLPPL (PHLPP2) deubiquitination by USP12-UAF1-WDR20
in human prostate cells. Transfer substrate access to a conditional
cytosolic cohort. DMWD activity on this exact client and accessibility
of KCTD17 tags are hypotheses. Compare USP46 access to WDR20 and
S473-AKT1 reset. Retain two PKA phosphates on the recovered enzyme.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_kctd17 import tagged, two
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uchl3 import Deconjugation
from runs.contributions.l09_wdr20 import Wdr20Contact, wdr20
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rescue(Deconjugation):
    source = (
        "Borrow UCHL3 1/(U T) dilute cleavage, buffered water. Assume "
        "equal activities at matched cytosolic abundance and negligible "
        "basal turnover by USP12-UAF1 alone. Release one tag package "
        "without resolving chain length or counting free monomers."
    )


pair, dmwd, first, second, packages = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "cytosolic_usp12_uaf1", "available_dmwd", "usp12_uaf1_dmwd",
        "usp12_uaf1_wdr20", "phlpp2_recovered_tag_packages",
    )
)
# Match USP46 assembly with one limiting coactivator per pair.
parts: tuple[Component, ...] = (
    *(part for cofactor, active, name in ((dmwd, first, "dmwd"), (wdr20, second, "wdr20"))
      for part in (
          Wdr20Contact(inhibitor=pair, partner=cofactor, bound=active).named("usp12_" + name),
          Rescue(enzyme=active, adduct=tagged, peptide=two, free=packages).named("phlpp2_" + name),
      )),
    Access(pool=pair).named("usp12_uaf1_access"),
    Access(pool=wdr20).named("free_wdr20_access"),
    Access(pool=tagged).named("tagged_phlpp2_access"),
    synthesis(pair, 0 * U / T, source="Optional preformed USP12-WDR48 pair."),
    degradation(pair, 0.1 / T, source="Assume 10 T idle lifetime as for UCHL3."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
