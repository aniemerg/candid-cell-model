"""Human-GEM 2.2.0 MAR00486 (CC BY 4.0), RHEA:35728.
Vary free carnitine at matched cytosolic lauroyl-CoA and compare
matrix MCAD access against glycerol-3-phosphate capture. Count
one C12 in each ester or LPA, with one free cytosolic CoA released
on transfer. Do not pool with C18:1 LPA or peroxisomal C12.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_cact_c12 import ester_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_oleoyl import ReversiblePair, carnitine, cpt1
from runs.contributions.l11_gpat4 import GlycerolAcylation, enzyme, glycerol3p, coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LaurateTransfer(GlycerolAcylation):
    source = (
        "Select GPAT4 Q86UL3 per MAR00486. PMID 18238778 supports "
        "long-chain preference. Treat C12 turnover as conditional, "
        "at an assumed tenth of the C18:1 dilute scale, 0.1/(U² T). "
        "Retain the product as 1-lauroyl glycerol-3-phosphate."
    )


class LaurateExchange(ReversiblePair):
    source = (
        "Extend the C12 exchange in l08_cact_c12 to outer CPT1A. "
        "Assume symmetric dilute 1/(U² T) as for long chains."
    )


chain = cell.stock(cytosol, "lauroyl_coa", U)
lpa = cell.stock(cytosol, "er_1_lauroyl_lpa", U)
parts: tuple[Component, ...] = (
    LaurateTransfer(active=enzyme, donor=chain, acceptor=glycerol3p, product=lpa,
                    released=coa, activity=0.1 / (U * U * T)),
    LaurateExchange(sites=cpt1, left=chain, cosubstrate=carnitine, right=ester_c, coproduct=coa),
    Access(pool=chain).named("cytosolic_lauroyl_access"),
    Access(pool=ester_c).named("cytosolic_lauroylcarnitine_access"),
)
start: dict[Stock, Quantity] = {chain: 0 * U, lpa: 0 * U}
