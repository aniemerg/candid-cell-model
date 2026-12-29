"""Compare CTNNA1 recovery at fixed CDH11 with varying apposed CDH8.
Each contact holds one local CDH11, p120, alpha-catenin and either
beta-catenin or JUP, plus a single external CDH8 site.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l05_cdh11_alpha import beta_bound, gamma_bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CdhEightRecognition(TransContact):
    source = (
        "Reactome 99 R-HSA-9833672 PMID 10861224 type II cadherin "
        "heterotypic binding. Select alpha-bearing contacts and assume "
        "dissociation before tail turnover. Buffer calcium and match "
        "l02_nrxn2 1/(U T) encounter, 2 T mean residence for both tails."
    )


opposed = cell.stock(cytosol, "opposed_cdh8", U)
beta = cell.stock(cytosol, "cdh11_beta_trans_cdh8", U)
gamma = cell.stock(cytosol, "cdh11_gamma_trans_cdh8", U)
parts: tuple[Component, ...] = (
    Access(pool=opposed).named("opposed_cdh8_access"),
    Access(pool=beta_bound).named("cdh11_beta_bound_access"),
    Access(pool=gamma_bound).named("cdh11_gamma_bound_access"),
    CdhEightRecognition(receptor=beta_bound, sites=opposed, occupied=beta).named("cdh11_beta_cdh8"),
    CdhEightRecognition(receptor=gamma_bound, sites=opposed, occupied=gamma).named("cdh11_gamma_cdh8"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (opposed, beta, gamma)}
