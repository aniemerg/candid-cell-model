"""Conditional proximal tubule response to extracellular gastrin.
Compare Na/H flux and SGK2 reserve across CCKBR occupancies. One
marked exchanger sequesters a lattice unit until l11_slc9a3 resets
it and releases phosphate. That pool resolves mark count only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_cckbr import g
from runs.contributions.l01_fscn1 import kinase
from runs.contributions.l06_tek import pip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_slc9a3 import carrier, marked, lattice


class GastrinWithdrawal(Component):
    source = (
        "PMID 23275470 proximal tubule cells from one human donor. "
        "Gastrin-linked NHE3 phosphorylation (reported S552), uptake "
        "and lower exchange with PI3K and conventional PKC dependence. "
        "Assume cortical PRKCA supports effective transfer, direct "
        "kinase identity unresolved. Require gastrin-bound CCKBR, "
        "permissive surface PIP3 and calcium with assumed 0.5 U "
        "midpoints. No Akt requirement. Track only uptake-associated "
        "marking, lumping capture at twice basal NHE3 coat rate at "
        "unit ATP and kinase under full recruitment."
    )
    receptor: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * U * T), nonnegative=True)
    _signal = receptor / (0.5 * U + receptor) * lipid / (0.5 * U + lipid) * ca / (0.5 * U + ca)
    mark = cycle(rate=rate * _signal * kinase * surface * coat * donor,
                 per_cycle=[move(1, surface, captured), spend(1, coat), move(1, donor, spent)],
                 publish_extent=True)


parts: tuple[Component, ...] = (
    GastrinWithdrawal(receptor=g, lipid=pip3, ca=calcium, kinase=kinase, surface=carrier,
                      coat=lattice, captured=marked, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {}
