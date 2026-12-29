"""Q9BQT9. PMC7335786 supports direct calsyntenin-3 binding
to beta-neurexin and functional preference for SS4-positive forms.
Select a neuronal NRXN1-beta precursor in l04_slm1. Keep this
positive isoform distinct from the LRRTM2-compatible minus pulse.
Opposing CLSTN3 is a finite boundary input like NLGN1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import translation as tr, l11_copii as coat
from runs.contributions.l02_nrxn2 import TransContact, sites
from runs.contributions.l04_slm1 import targets
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PositiveContact(TransContact):
    source = (
        "Assume compatible NLGN1 sites (PMC2896269) and CLSTN3 "
        "contacts compete for one extracellular LNS region. Borrow "
        "NRXN2 association 1/(U T) and 2 T residence for each. "
        "Buffered calcium and no inference of synaptic output."
    )


message = targets["plus"][2]
engaged, er, loaded, outbound, golgi, surface, sites3, contact, alternative = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "ribosomes_nrxn1_beta_as4_plus", "er_nrxn1_beta_as4_plus", "copii_nrxn1_beta_as4_plus",
        "outbound_nrxn1_beta_as4_plus", "golgi_nrxn1_beta_as4_plus", "surface_nrxn1_beta_as4_plus",
        "opposing_clstn3_sites", "nrxn1_beta_as4_plus_clstn3", "nrxn1_beta_as4_plus_nlgn1",
    )
)
# Assume rapid insertion on translation and NRXN2-like COPII traffic.
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=er).named("translate_nrxn1_plus"),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("nrxn1_plus_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("nrxn1_plus_delivery"),
    Access(pool=surface).named("nrxn1_plus_access"),
    PositiveContact(receptor=surface, sites=sites3, occupied=contact).named("nrxn1_plus_clstn3"),
    PositiveContact(receptor=surface, sites=sites, occupied=alternative).named("nrxn1_plus_nlgn1"),
)
# Vary SLM1 at equal precursor and compare CLSTN3 and NRXN2 contacts.
# Both contacts retain one delivered chain. Only loaded holds COPII.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
