"""P54253. PMID 21475249 reports human ATXN1-CBF1 interaction,
HEY1 promoter occupancy and repression. Select wild-type nuclear
ATXN1 and the existing repressive RBPJ (CBF1) cohort during low
Notch activity. Model functional exclusion from the HEY1 template
without claiming physical overlap with NFI or PTOV1 binding.

At fixed limiting RBPJ compare HEY1 transcription and HES1 sites
retained by PTOV1 with and without ATXN1. A blocked site reserves
one RBPJ and one ATXN1 until release. Include it in the original
HEY1 promoter total. Assume no new protein turnover or productive
transcription from this state over the short occupancy pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_nfix import vacant
from runs.contributions.l07_ptov1 import RepressiveCapture, rbpj
from runs.nuclear_inventory import cell, nucleus


class AtaxinCapture(RepressiveCapture):
    source = "Match PTOV1 1/(U² T) joint recruitment and 2 T residence to isolate RBPJ partition."


factor = cell.stock(nucleus, "available_atxn1", U)
bound = cell.stock(nucleus, "hey1_atxn1_rbpj", U)
parts: tuple[Component, ...] = (
    AtaxinCapture(factor=factor, partner=rbpj, available=vacant, occupied=bound),
)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
