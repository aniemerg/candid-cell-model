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
from runs.contributions.l10_ampk import active as gamma2
from runs.contributions.l10_gamma3 import active as gamma3
from runs.contributions.l10_alpha2 import active as alpha2_gamma3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PrpsMark(AMPKInput):
    source = (
        "PMID 29074724 energy stress study. AMPK phosphorylation of "
        "PRPS1 S180 or PRPS2 S183 favors inactive monomers. Use "
        "alpha2 in beta2-gamma1 or beta1-gamma3 and alpha1 in "
        "beta1-gamma2/3 without claiming isoform specificity. "
        "OPM-Q9UGJ0-P60891 gamma2 senses AMP. PMID 26542978 "
        "supports stronger AMP allostery of gamma1/2 than gamma3 "
        "at 5 mM ATP. Borrow l05_ampk_eef2k tenfold versus unity "
        "ceilings, 0.5 U offset and nominal 1/T at unit "
        "ATP and trimer before allostery from l06_prps1_s180 basal "
        "scale. Assume dilute accessible sites and rapid reassortment. "
        "No reassembly during this pulse."
    )


s183 = cell.stock(cytosol, "prps2_ps183_monomer", U)
parts: tuple[Component, ...] = (
    *(PrpsMark(trimer=trimer, kinase=site, marked=product, signal=amp, atp=atp_c,
               adp=adp_c, boost=boost, activity=1 / (U * U * T)).named(prefix + name)
      for trimer, boost, prefix in ((active, 9, "gamma1_"), (gamma2, 9, "gamma2_"),
                                    (gamma3, 0, "a1g3_"), (alpha2_gamma3, 0, "a2g3_"))
      for site, product, name in ((prps1, monomer, "prps1_s180"), (prps2, s183, "prps2_s183"))
      # l06_prps1_s180 owns alpha2-beta1-gamma3 on PRPS1.
      if not (trimer is alpha2_gamma3 and site is prps1)),
    Access(pool=prps2).named("free_prps2_access"),
    degradation(s183, 0.05 / T, source="Borrow active PRPS2 20 T residence."),
)
start: dict[Stock, Quantity] = {s183: 0 * U}
