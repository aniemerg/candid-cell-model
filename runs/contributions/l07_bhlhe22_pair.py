"""R-HSA-9761095 precedes R-HSA-9761110 in the CDH11 model.

Separate solution homodimerization from DNA binding. At fixed scarce
intronic sites the remaining free dimers can buffer free BHLHE22
against turnover. Dissociation from DNA returns a pair before monomers
become available. Sum twice the free pair, bound and PRDM8-recruited
pools plus monomers to compare with cumulative supply minus free loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_bhlhe22 as intron
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class BhlhePair(Component):
    source = "Assume 1/(U T) effective association including pair symmetry and 2 T dimer lifetime."
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=k * monomer * monomer, per_cycle=[spend(2, monomer), form(1, dimer)])
    split = cycle(rate=off * dimer, per_cycle=[spend(1, dimer), form(2, monomer)])


class IntronDock(BAF45Binding):
    source = "PMID 22284184. Borrow ZEB2-Sp1 CDH11 association and residence at competent sites."


dimer = cell.stock(nucleus, "free_bhlhe22_homodimer", U)
parts: tuple[Component, ...] = (
    BhlhePair(monomer=intron.bhlhe22, dimer=dimer),
    RemodelerAccess(pool=dimer).named("bhlhe22_pair_access"),
    IntronDock(scaffold=intron.site, partner=dimer, assembled=intron.bound),
)
start: dict[Stock, Quantity] = {dimer: 0 * U}
