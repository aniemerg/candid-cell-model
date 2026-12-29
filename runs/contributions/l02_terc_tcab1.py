"""PMID 25467444. Do mature TERC and U93 compete for folded TCAB1?

After NAF1 replacement use the existing H/ACA-bound TERC, with
the CAB site accessible. Resolve reversible Cajal body retention
and nucleolar diversion within the nucleus. No TERT loading or
telomere modification inferred. CCT4 enters through assembled CCT
and the TCAB1 folding pulse, never as a free nuclear RNA carrier.

Vary CCT4 input at fixed TCAB1 chain, U93 and TERC precursor.
Compare Cajal body U93 and TERC partition. Each new state retains
one TERC and its matched H/ACA set. Only the Cajal body state also
holds one TCAB1. No second ATP charge for nuclear partitioning.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_tcab1 import factor
from runs.contributions.l06_terc import stable
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class TercRetention(SkaPairing):
    source = "Match U93 unit-input capture and 2 T Cajal body residence without assuming selectivity."


class TercDiversion(Component):
    source = "Assume U93-like 1 T diversion of mobile H/ACA RNA and 2 T retention."
    mobile: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    entry = parameter(1 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=mobile, target=stored, rate=entry * mobile, publish_total=True)
    leave = flow(source=stored, target=mobile, rate=exit_rate * stored)


cajal = cell.stock(nucleus, "cajal_tcab1_terc_haca", U)
stored = cell.stock(nucleus, "nucleolar_terc_haca", U)
parts: tuple[Component, ...] = (
    Access(pool=stable).named("terc_haca_partition"),
    TercRetention(first=stable, second=factor, pair=cajal),
    TercDiversion(mobile=stable, stored=stored),
)
start: dict[Stock, Quantity] = {cajal: 0 * U, stored: 0 * U}
