"""A retained SUMO1-NPM1 fraction partitions two ribosome pathways.

R-HSA-4086088 and PMID 17535915 identify K263 as a major candidate
site. Treat increased nucleolar residence as a conditional hypothesis.
A site substitution cannot isolate a pure SUMO effect. Resolve one
tag per available functional unit without specifying oligomer size.
During residence retain nucleolar RPS9 access but exclude the shuttling
contribution to NMD3 passage. No change to RPS9 affinity assumed.

At equal NPM1 and RPS9 compare transfer on and off. Track free
chaperone for late large subunit export and protected RPS9 versus
processome loading. Count each held state in both protein balances.
One charged UBC9 becomes free per tagged NPM1. Keep the SUMO1
through RPS9 release and ignore editing in this short residence window.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_nmd3 import npm1
from runs.contributions.l05_rps9 import Rps9Protection, free as rps9
from runs.contributions.l07_dnmt1_sumo import DNMT1Conjugation
from runs.contributions.l09_arf import charged, free
from runs.nuclear_inventory import cell, nucleus


class Npm1Tag(DNMT1Conjugation):
    source = "PMID 17535915. Borrow DNMT1 1/(U T) effective UBC9 transfer, E3 implicit."


class ResidentCapture(Rps9Protection):
    source = "PMC2414277. Match shuttling NPM1 1/(U T) capture and 1 T residence."


resident = cell.stock(nucleus, "nucleolar_sumo1_npm1", U)
held = cell.stock(nucleus, "sumo1_npm1_rps9", U)
start: dict[Stock, Quantity] = {resident: 0 * U, held: 0 * U}
parts: tuple[Component, ...] = (
    Npm1Tag(loaded=charged, spent=free, reader=npm1, modified=resident),
    ResidentCapture(free=rps9, chaperone=resident, held=held),
)
