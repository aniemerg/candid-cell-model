"""Q8WYL5 and P60981. PMID 11832213 supports direct Slingshot
phosphatase activity on ADF/cofilin. Transfer l12_ssh1's filament
stimulation and dilute turnover to the DSTN Ser3 mark. Recovered
destrin can reenter the LIMK2 substrate competition or contribute to
filament loss. Existing SSH1 effects on cofilin-1 remain separate.

Compare free ACTB return with a marked DSTN pulse at limiting SSH1.
Free plus marked destrin is fixed. Each removal returns one inorganic
phosphate. Each disassembly event transfers one polymer subunit with
the same implicit nucleotide accounting as destinations.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_limk2 import adf, modified
from runs.contributions.l12_ssh1 import CofilinRecovery, active
from runs.expression_inventory import actb_protein


class DestrinRecovery(CofilinRecovery):
    source = __doc__


class DestrinLoss(Component):
    source = (
        "PMC5505867 reports stronger ADF than cofilin-1 depolymerization "
        "in vitro. Assume twofold l12_limk1 net release at equal free "
        "amount in the dilute regime. Do not transfer saturated end rates."
    )
    active: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    turnover = parameter(0.2 / (U * T), nonnegative=True)
    release = flow(source=polymer, target=monomer, rate=turnover * active * polymer, publish_total=True)


parts: tuple[Component, ...] = (
    DestrinRecovery(phosphatase=active, inactive=modified, free=adf, polymer=filament, pi=phosphate_c),
    DestrinLoss(active=adf, polymer=filament, monomer=actb_protein),
)
start: dict[Stock, Quantity] = {}
