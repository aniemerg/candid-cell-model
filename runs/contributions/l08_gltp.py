"""Nonvesicular redistribution of a GlcCer pulse between cytosolic faces.

Q9NZD2 row 725876. The human GLTP lactosylceramide structure (PMID
15329726) motivates a single occupied pocket. Extrapolate to GlcCer.
PMC10910339 discusses GLTP-mediated transfer of cytosol-facing GlcCer.
Treat access to ATP10B-flipped lipid and a Golgi acceptor as a hypothesis.
Never take lipid directly from a luminal leaflet. Assume equivalent
membrane activities per U and no imposed direction or net ATP cost here.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs import expression_sources
from runs.contributions.l12_atp10b import glc_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GltpExchange(Component):
    source = (
        "Assume rapid cytosolic diffusion. At 1 U free carrier, extraction "
        "has a mean delay of 1 T. Release to each accessible membrane "
        "has a 0.5/T hazard. Retirement applies only to free GLTP."
    )
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    extraction = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=extraction * free * membrane,
        per_cycle=[spend(1, free), spend(1, membrane), form(1, occupied)],
        publish_extent=True,
    )
    deposit = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, free), form(1, membrane)],
        publish_extent=True,
    )


class GltpAccess(Component):
    source = "Allow two encounter opportunities per carrier per T across both membranes."
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


free = cell.stock(cytosol, "free_gltp", U)
bound = cell.stock(cytosol, "gltp_bound_glccer", U)
golgi = cell.stock(cytosol, "golgi_cytosolic_leaflet_glccer", U)
lysosomal = GltpExchange(free=free, occupied=bound, membrane=glc_out).named("lysosomal_gltp")
recipient = GltpExchange(free=free, occupied=bound, membrane=golgi).named("golgi_gltp")
parts: tuple[Component, ...] = (
    lysosomal, recipient, GltpAccess(pool=free).named("free_gltp_access"),
    GltpAccess(pool=bound).named("loaded_gltp_access"),
    synthesis(free, 0.01 * U / T, source="Assume replacement at 0.5 U free carrier."),
    degradation(free, 0.02 / T, source="Borrow 50 T protein lifetime from ATP10B."),
)
# Count bound in the GLTP balance and in glc_in + glc_out + bound + golgi + both surface leaflets.
start: dict[Stock, Quantity] = {free: 0.5 * U, bound: 0 * U, golgi: 0 * U}


# GLTP (UniProt Q9NZD2) supplies the cytosol pool read by GltpExchange.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GLTP", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
