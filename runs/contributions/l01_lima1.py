"""EPLIN side binding partitions the RAB40B client and actin polymer.

Q9UHB6, PMID 12566430 reports at least two actin contacts, filament
stabilization and decreased Arp2/3-dependent branching. Approximate
bridging by two sequential contacts with existing filament segments.
Assume side occupancy excludes branching on those segments and keeps
bound EPLIN out of the accessible tagging pool until release. No
direct effect on monomer elongation assigned. Hepatocyte half-lives
56.336 and 61.469 h (PMID 29449567) cannot set local contact residence.

At matched untagged EPLIN vary RAB40B loading and compare Arp2/3
recruitment. Count single and bridge once each in EPLIN totals along
with mobile and tagged. Add one and two ACTB equivalents respectively
to polymer totals. Keep the original ubiquitin accounting.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.destinations import filament
from runs.contributions.l01_nexn import NexilinContact
from runs.contributions.l09_rab40b import client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EplinContact(NexilinContact):
    source = "Borrow nexilin encounter 1/(U T) and 2 T residence at both sites."


single = cell.stock(cytosol, "eplin_one_actb", U)
bridge = cell.stock(cytosol, "eplin_two_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=client).named("mobile_eplin_access"),
    Access(pool=single).named("eplin_second_site_access"),
    EplinContact(receptor=client, sites=filament, occupied=single).named("eplin_first"),
    EplinContact(receptor=single, sites=filament, occupied=bridge).named("eplin_second"),
)
start: dict[Stock, Quantity] = {single: 0 * U, bridge: 0 * U}
