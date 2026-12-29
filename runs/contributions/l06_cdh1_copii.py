"""Reactome R-HSA-9816273, human ER to Golgi CDH1 transport black box.
Assume conventional COPII for both complexes, without isoform preference.
Borrow l11_copii capture 0.9/(U T), release 1.6/T and transit 0.8/T.
At fixed PCSK9 input vary ER cadherin. Count loaded complexes against
shared coat capacity and both loaded and uncoated states against cargo.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_procdh1 as cargo
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


beta, gamma, outbound_beta, outbound_gamma = (
    cell.stock(cytosol, name, U) for name in (
        "copii_cdh1_ctnnb1", "copii_cdh1_jup", "outbound_cdh1_ctnnb1", "outbound_cdh1_jup",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=cargo.first, capacity=free, loaded=beta, outbound=outbound_beta,
            arrived=cargo.golgi_beta).named("cdh1_beta_export"),
    Budding(cargo=cargo.second, capacity=free, loaded=gamma, outbound=outbound_gamma,
            arrived=cargo.golgi_gamma).named("cdh1_gamma_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (beta, gamma, outbound_beta, outbound_gamma)}
