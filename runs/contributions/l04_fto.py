"""Oxidatively remove WMM marks before nuclear end processing.

Q9C0B1 GO:1990931. Human cell and enzyme data (PMID 22002720) support
nuclear m6A as a substrate. Assume accessibility on the existing minor
RNA reporter, without asserting gene specificity. Restore the same
unmarked joined substrate, allowing new SAM expenditure upon rewriting.
Do not alter the separate PCIF1 cap-adjacent cohort.

Use the KDM4A module's net oxidation stoichiometry, buffered oxygen
and Fe(II), fast nuclear exchange and assumed 2 T waiting at unit enzyme
and 2-oxoglutarate. Pool intermediate chemistry through formaldehyde
release. No nucleotide debit. This borrows an illustrative rate law,
not histone substrate specificity or a measured FTO turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l03_bbox1 as carbon, l04_minor_activation as minor
from runs.contributions import l04_wmm as wmm, l07_kdm4a as oxidation
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RNAOxidation(oxidation.K36Loss):
    source = "Q9C0B1. One internal methyl group and one 2-oxoglutarate per net reaction."


class MarkedAccess(Component):
    source = "Assume the same 3/T access scale as joined RNA across oxidation and processing."
    available: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)


active = cell.stock(nucleus, "active_fto", U)
released = cell.stock(nucleus, "fto_formaldehyde", U)
reaction = RNAOxidation(
    enzyme=active, substrate=wmm.tagged, product=minor.joined, keto=carbon.keto,
    succinate=carbon.succinate, gas=carbon.gas, released=released,
)
parts: tuple[Component, ...] = (
    reaction, MarkedAccess(available=wmm.tagged),
    synthesis(active, 0.1 * U / T, source="Effective nuclear FTO delivery."),
    degradation(active, 0.1 / T, source="Assume 10 T replacement like WMM."),
)
start: dict[Stock, Quantity] = {active: 1 * U, released: 0 * U}
