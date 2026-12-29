"""Optional colonic apical CFTR cohort, initially absent.

Q13237 RHEA:17989. PMID 11042348 reports cGMP-responsive chloride
transport and CFTR phosphorylation in human colon models. Assume
direct phosphorylation, collapsing multiple regulatory marks to a
single effective phosphate giving the same primed state as PKA.
Borrow the two-site occupancy and illustrative rate of l12_prkg2,
which owns PRKG2 turnover. Its low substrate approximation neglects
competition for kinase. Hold airway-specific LMTK2 input off here.

With an unprimed channel pulse and a cyclase input vary kinase supply
and compare chloride transfer before basal uptake. Each primed channel
costs ATP and returns ADP. Count dormant, surface and internal forms
together and sum chloride on both sides of the membrane.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l10_cyclase import cgmp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_lmtk2 import surface
from runs.contributions.l12_prkg2 import ApicalMarking, kinase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


dormant = cell.stock(cytosol, "cftr_surface_unprimed", U)
prime = ApicalMarking(kinase=kinase, cyclic=cgmp, free=dormant, marked=surface,
                      atp=atp_c, adp=adp_c).named("cftr_apical_priming")
parts: tuple[Component, ...] = (prime,)
start: dict[Stock, Quantity] = {dormant: 0 * U}
