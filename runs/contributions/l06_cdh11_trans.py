"""Vary finite external CDH11 at matched CDH8. Count one local and
one external cadherin per homotypic contact. Only the local alpha,
p120 and beta or JUP enter intracellular balances.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_cdh11_alpha import beta_bound, gamma_bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CdhElevenTrans(TransContact):
    source = (
        "Reactome 99 R-HSA-9833674 homotypic CDH11. Match CDH8 "
        "1/(U T) encounter and 2 T residence to isolate external "
        "partner supply. Assume calcium permissive and one opposing "
        "site per completed local tail. Release before CTNNA1 exchange."
    )


opposed = cell.stock(cytosol, "opposed_cdh11", U)
beta = cell.stock(cytosol, "cdh11_beta_trans_cdh11", U)
gamma = cell.stock(cytosol, "cdh11_gamma_trans_cdh11", U)
parts: tuple[Component, ...] = (
    Access(pool=opposed).named("opposed_cdh11_access"),
    CdhElevenTrans(receptor=beta_bound, sites=opposed, occupied=beta).named("cdh11_beta_homotypic"),
    CdhElevenTrans(receptor=gamma_bound, sites=opposed, occupied=gamma).named("cdh11_gamma_homotypic"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (opposed, beta, gamma)}
