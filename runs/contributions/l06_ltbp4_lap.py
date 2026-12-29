"""Compare LTBP1 deposition and COPII occupancy at equal precursor
and varying ER LTBP4. Preserve the latent dimer and both prodomains
after processing. Keep secreted latent cargo separate from structural
LTBP4 already available on elastic fibres.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_ltbp1_lap import LatentAssembly, precursor, furin
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LatentFour(LatentAssembly):
    source = (
        "R-HSA-2395364 PMID 12429738 TGF-beta1 association, PMID "
        "10930463 LTBP binding comparison. Represent weaker LTBP4 "
        "capture by one tenth the LTBP1 association coefficient as "
        "a sensitivity assumption. Borrow 1 T unit FURIN processing, "
        "one COPII slot and 2 T secretion as for LTBP1."
    )


binding, cargo, loaded, outbound, golgi, processed, latent = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_free_ltbp4", "er_ltbp4_protgfb1", "copii_ltbp4_protgfb1", "outbound_ltbp4_protgfb1",
        "golgi_ltbp4_protgfb1", "golgi_ltbp4_lap_tgfb1", "external_ltbp4_lap_tgfb1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("protgfb1_dimer_access"),
    LatentFour(binding=binding, precursor=precursor, cargo=cargo, golgi=golgi,
               enzyme=furin, processed=processed, bind=0.1 / (U*T)),
    Budding(cargo=cargo, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("ltbp4_export"),
    SurfaceDelivery(arrived=processed, exposed=latent).named("ltbp4_secretion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
