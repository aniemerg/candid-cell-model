"""Partition CERT cargo between ceramide kinase and sphingomyelin synthesis.

At fixed ER ceramide, compare SGMS1-derived DAG and downstream SMPD3 flux.
Count one ceramide backbone in C1P alongside free ceramide and SM, and
one ATP-derived phosphate per C1P.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_osbp import golgi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CeramideKinase(Component):
    source = (
        "Q8TCT0 RHEA:17929, PMID 17392267 trans-Golgi CERK uses CERT "
        "cargo, mainly C16:0 and C18:0 products. Assume rapid ceramide "
        "leaflet equilibration with luminal SGMS1, cytosolic MgATP and "
        "permissive calcium. PMID 11956206 apparent Km 32 micromolar "
        "ATP and 187 micromolar C8 ceramide. No C8 affinity transferred. "
        "Assume half-maximal ATP response at 0.03 U and dilute long-chain "
        "ceramide. Match unit SGMS1 hazard at saturating ATP, sharing "
        "up to twice this rate. Protons buffered."
    )
    kinase: Stock = reads_amount(U)
    cer: Stock = reads_amount(U)
    c1p: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    half = parameter(0.03 * U, within=(0.0001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    access = share(cer, capacity=limit * cer, grant=proportional)
    transfer = cycle(rate=activity * kinase * cer * atp / (half + atp),
                     per_cycle=[move(1, cer, c1p), move(1, atp, adp)], publish_extent=True)


enzyme = cell.stock(cytosol, "tgn_active_cerk", U)
product = cell.stock(cytosol, "golgi_ceramide_1_phosphate", U)
route = CeramideKinase(kinase=enzyme, cer=golgi, c1p=product, atp=atp_c, adp=adp_c)
supply = synthesis(enzyme, 0 * U / T, source="Optional pulse of TGN-localized CERK.")
loss = degradation(enzyme, 0.02 / T, source="Borrow SGMS1 50 T effective lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, product: 0 * U}
