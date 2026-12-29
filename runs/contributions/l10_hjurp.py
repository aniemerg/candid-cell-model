"""R-HSA-9929884. Compare Mis18 deposition and HJURP release at
matched licensed sites and different nuclear cyclin A2-CDK1 input.
Each withheld dimer still holds two HJURP, two CENP-A and two H4.
Follow the interval before phosphatase reset with residual kinase,
not sustained activity throughout G1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_mis18 import cargo
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_fzr1 import FzrPhosphorylation, nuclear, atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class HjurpExclusion(FzrPhosphorylation):
    source = (
        "PMID 28017591 cyclin A-dependent inhibition of human HJURP "
        "centromere localization. Select CDK1 per Reactome and apply "
        "to loaded dimers, one effective mark per chain in either order. "
        "Assume the first mark blocks recruitment without dissociating "
        "histones. Borrow FZR1 transfer 1/(U² T) per remaining chain."
    )


single = cell.stock(nucleus, "hjurp_cargo_one_mark", U)
double = cell.stock(nucleus, "hjurp_cargo_two_marks", U)
parts: tuple[Component, ...] = (
    Access(pool=cargo).named("loaded_hjurp_dimer_access"),
    *(HjurpExclusion(kinase=nuclear, target=before, modified=after, available=n,
                     atp=atp_c, adp=adp_c).named(f"hjurp_mark_{3-n}")
      for before, after, n in ((cargo, single, 2), (single, double, 1))),
)
start: dict[Stock, Quantity] = {single: 0 * U, double: 0 * U}
