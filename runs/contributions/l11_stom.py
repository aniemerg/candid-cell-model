"""Vary STOM sites at equal initial surface GLUT1. Compare glucose
influx and G6P supply before appreciable protein loss. Include paired
in both surface totals. Only free GLUT1 enters existing retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions import l08_gck as other
from runs.contributions.l08_glut1 import ConstitutiveGlucose, carrier, glucose, outside
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StomatinContact(SkaPairing):
    source = (
        "P27105 PMID 11287341 Clone 9 cells, ~10% and ~70% less basal "
        "glucose transport in two clones with unchanged surface GLUT1. "
        "Assume one effective STOM site per GLUT1 and transient contact "
        "1/(U T), release 0.5/T. Choose half turnover on bound carrier "
        "as a sensitivity value within observed whole-cell effects. "
        "Keep Km fixed and extrapolate same scaling to existing residual "
        "mannose and glucosamine routes. No substrate switch inferred. "
        "PMID 35579278 EV2 Tab3 3.61e6 total STOM copies/hepatocyte "
        "does not establish accessible surface sites."
    )


site = cell.stock(cytosol, "surface_stomatin_site", U)
paired = cell.stock(cytosol, "surface_stomatin_glut1", U)
parts: tuple[Component, ...] = (
    StomatinContact(first=site, second=carrier, pair=paired),
    Access(pool=carrier).named("glut1_surface_access"),
    # The site pool is now spent by this contact and by the ASIC5 contact
    # of l08_asic5_stomatin, R-HSA-8863494, so the two draws need one
    # published split. Declared here with the stock; no import of that
    # module is added.
    Access(pool=site).named("surface_stomatin_site_access"),
    Access(pool=other.glcn_out).named("external_glucosamine_access"),
    ConstitutiveGlucose(carrier=paired, outside=outside, inside=glucose,
                        turnover=0.5 / T).named("stom_glut1_glucose"),
    other.MannoseExchange(sites=paired, gi=glucose, go=outside, mi=other.mannose,
                          mo=other.bath, ai=other.sugar, ao=other.glcn_out,
                          turnover=0.5 / T).named("stom_glut1_other_sugars"),
)
start: dict[Stock, Quantity] = {site: 0 * U, paired: 0 * U}
