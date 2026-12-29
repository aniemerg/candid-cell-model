"""RB1 can intercept nuclear Trip230 before thyroid receptor capture.

Q15643, PMID 9256431. Rb binding and reduced Trip230-dependent TR
reporter activation motivate a nonproductive binary state. The two
binding regions are distinct. Treat the RB1-bound form as unavailable
for productive handoff, without inferring overlapping interfaces or
displacement of prebound receptor. Assume the existing available RB1
pool is competent. Only free Trip230 can leave the nucleus.

At equal TRIP11, T3 and marked THRB compare RB1 capture enabled or
absent. Follow TRIP11 left for Golgi anchoring, Mediator recruitment
and RB1 left for E2F3 masking. The pair holds one RB1 and one Trip230
until release, without additional ligand or SUMO. The 147000 total
copies and 30.025–31.526 h half-lives in hepatocytes (PMIDs 35579278
and 29449567) cannot set mobile nuclear units or an exchange time in T.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_trip230 import nuclear
from runs.contributions.l07_e2f import rb1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.nuclear_inventory import cell, nucleus


class RbTripContact(NucleosomeContact):
    source = "PMID 9256431. Match THRB encounter 1/(U T) and assume 2 T residence."


held = cell.stock(nucleus, "rb1_trip230", U)
parts: tuple[Component, ...] = (RbTripContact(reader=rb1, free=nuclear, bound=held),)
start: dict[Stock, Quantity] = {held: 0 * U}
