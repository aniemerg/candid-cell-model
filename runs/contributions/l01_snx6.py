"""Complete the SNX6 motor-coupling unit from a finite SNX1 pool.

Q9UNH7, PMID 31576058 supports ESCPE-1 heterodimer assembly.
Select SNX1:SNX6 as the prelocalized sorting unit in the conditional
DCTN1 route. Do not infer that VPS26B is an ESCPE-1 subunit or
assign its generic cargo to a particular receptor.

Replace preassembled nexin with separate SNX1 and SNX6. Compare
motor recruitment and TGN return with increasing SNX1. Free unit,
carrier and traveling each retain one of both subunits. Assume a
short trafficking pulse. Hepatocyte totals of ~52100 copies/cell
(PMID 35579278) and half-lives 124.397 and 133.463 h (PMID 29449567)
do not determine local availability or residence in T.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dctn1 import nexin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalHeterodimer(TransContact):
    source = (
        "Assume 1/(U T) local association and 2 T dwell before capture, "
        "matching carrier packaging. Allow breakup only on cargo release."
    )


one = cell.stock(cytosol, "endosomal_free_snx1", U)
six = cell.stock(cytosol, "endosomal_free_snx6", U)
parts: tuple[Component, ...] = (
    Access(pool=nexin).named("snx1_snx6_access"),
    # SNX1 here and SNX2 in l01b_snx2_snx6 both pair with free SNX6.
    Access(pool=six).named("endosomal_snx6_access"),
    EndosomalHeterodimer(receptor=one, sites=six, occupied=nexin),
)
start: dict[Stock, Quantity] = {one: 0 * U, six: 0 * U}
