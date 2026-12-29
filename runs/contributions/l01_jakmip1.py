"""Dendritic GABA-B delivery competes with GRIP1 for kinesin.

Q96N16, PMID 14718537 identifies Marlin-1 binding to GABBR1 and
PMID 17532644 links conventional kinesin to neuronal GABA-B transport.
Use one preassembled GABBR1/GABBR2 pair per cargo equivalent with
one available Marlin-1. Assume local fusion exposes one GABA site
on GABBR1. No assignment of channel conductance or G protein turnover.

Vary JAKMIP1 at matched receptor cargo. Compare GluA2 delivery and
GABA available to transporters. Each state holds one receptor pair.
Only the transit state holds motor and adaptor. Each liganded surface
receptor retains one extracellular GABA until release.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_taut import outside
from runs.contributions.l11_copii import SurfaceDelivery
from runs.contributions.l12_kif5c import ReceptorTransport, mobile, polymer, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MarlinTransport(ReceptorTransport):
    source = (
        "Borrow GRIP1 selection 0.5/(U² T), 1 U track half-scale, "
        "1 T transit at unit ATP and abundant tracks, one lumped ATP "
        "per delivery. Assume shared conventional kinesin pool."
    )


class GabaOccupancy(TransContact):
    source = "Assume reversible ligand capture at 1/(U T) and 2 T residence."


adaptor, cargo, loaded, arrived, surface, bound = states = tuple(
    cell.stock(cytosol, label, U) for label in (
        "available_jakmip1", "gabbr1_gabbr2_carrier", "kinesin_jakmip1_gabbr",
        "dendritic_gabbr_carrier", "surface_gabbr1_gabbr2", "gaba_gabbr1_gabbr2",
    )
)
parts: tuple[Component, ...] = (
    MarlinTransport(cargo=cargo, motor=mobile, adaptor=adaptor, track=polymer, loaded=loaded,
                    arrived=arrived, atp=atp_c, adp=adp_c, pi=phosphate_c),
    SurfaceDelivery(arrived=arrived, exposed=surface).named("dendritic_gabbr_fusion"),
    GabaOccupancy(receptor=surface, sites=outside, occupied=bound),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
