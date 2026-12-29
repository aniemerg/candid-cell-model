"""OPM-O43741-P60891 and OPM-P54619-P60891 describe one complex.
Compare PRPP available to NAMPT at matched pentose and ATP with
varying gamma1 trimer activation. Each mark moves one competent site
to a monomer and produces ADP. Only remaining active sites make AMP
from ATP during PRPP synthesis. Count PRPS1 ADP complexes separately.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_gamma1 import AMPKInput, active, atp_c, adp_c, amp
from runs.contributions.l06_prps1_s180 import monomer, prps1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_prps2 import prps2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PrpsMark(AMPKInput):
    source = (
        "PMID 29074724 energy stress study. AMPK phosphorylation of "
        "PRPS1 S180 or PRPS2 S183 favors inactive monomers. Use "
        "alpha2 catalytic sites in the beta2 scaffold gamma1 sensor "
        "trimer without claiming isoform specificity. Borrow gamma1 "
        "tenfold AMP ceiling, 0.5 U offset and nominal 1/T at unit "
        "ATP and trimer before allostery from l06_prps1_s180 basal "
        "scale. Assume dilute accessible sites and rapid reassortment. "
        "No reassembly during this pulse."
    )


s183 = cell.stock(cytosol, "prps2_ps183_monomer", U)
parts: tuple[Component, ...] = (
    *(PrpsMark(trimer=active, kinase=site, marked=product, signal=amp, atp=atp_c,
               adp=adp_c, boost=9, activity=1 / (U * U * T)).named(name)
      for site, product, name in ((prps1, monomer, "gamma1_prps1_s180"),
                                  (prps2, s183, "gamma1_prps2_s183"))),
    Access(pool=prps2).named("free_prps2_access"),
    degradation(s183, 0.05 / T, source="Borrow active PRPS2 20 T residence."),
)
start: dict[Stock, Quantity] = {s183: 0 * U}
