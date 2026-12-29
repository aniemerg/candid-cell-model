"""PMID 26538025, CCDC11/CFAP53 association with centriolar
satellite components and organization of PCM1. Test localization
by occupancy of one shared PCM1-positive opportunity. Link to the
nodal TTC25 route of PMID 33347437 as a cross-system hypothesis.
No direct PCM1 binding affinity or obligatory transit inferred.

Replace prelocalized CFAP53 with equal mobile input. Vary satellite
supply and compare BBS4 recruitment and ciliary TTC25 availability.
Count one opportunity and one CFAP53 in both site and TTC25-held,
one TTC25 only in held. Release requires prior cargo delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_cfap53 import site
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_c2cd3_capture import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteLocalization(BAF45Binding):
    source = (
        "Assume mobile CFAP53 equilibrates with organized PCM1 sites "
        "at 1/(U T) and 1/T departure as for satellite C2CD3."
    )


mobile = cell.stock(cytosol, "unlocalized_cfap53", U)
parts: tuple[Component, ...] = (
    Access(pool=site).named("cfap53_satellite_access"),
    SatelliteLocalization(scaffold=slots, partner=mobile, assembled=site,
                          release=1 / T).named("cfap53_pcm1"),
)
start: dict[Stock, Quantity] = {mobile: 0 * U}
