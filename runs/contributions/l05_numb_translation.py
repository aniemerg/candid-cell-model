"""O43347. PMID 11359897 supports Musashi1 repression of mouse
Numb translation and PMC2386104 supports competition with eIF4G
for PABP. Transfer to a conditional human NUMB p72 template with
a responsive 3' UTR. No isoform preference or condensate inferred.
Represent one PABP- and eIF4E-bearing message. Resolve alternative
footprints before initiation. Assume complete inhibition while
MSI1 holds the PABP interaction. Existing ribosomes can finish.

At matched p72 and ROBO3.1 templates vary MSI1. Compare committed
ribosomes and NUMB delivery to LNX1. Count MSI1 on either RNA
and one eIF4G while competent. Keep messages and factor totals
closed over this pulse. One translated chain per ribosome returned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l05_cap import CapPartner, scaffold
from runs.contributions.l06_robo31 import msi1
from runs.contributions.l09_lnx1 import numb
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NumbPartner(CapPartner):
    source = "Borrow MAP1B eIF4G kinetics. Use ROBO3.1 1/(U T) capture and 1/T release for MSI1."


message, inhibited, ready, engaged = (cell.stock(cytosol, name, U) for name in (
    "numb_p72_mrna_pabp", "numb_p72_msi1", "numb_p72_eif4g", "numb_p72_ribosomes",
))
parts: tuple[Component, ...] = (
    NumbPartner(cap=message, partner=msi1, occupied=inhibited,
                association=1 / (U * T), dissociation=1 / T).named("numb_msi1"),
    NumbPartner(cap=message, partner=scaffold, occupied=ready).named("numb_eif4g"),
    Access(pool=msi1).named("msi1_access"),
    Access(pool=message).named("numb_p72_message_access"),
    tr.Translation(message=ready, free=tr.free, engaged=engaged, product=numb).named("translate_numb_p72"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inhibited, ready, engaged)}
