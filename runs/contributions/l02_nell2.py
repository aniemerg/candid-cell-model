"""Q99435, PMID 32198364. Select pre-crossing ROBO3.1 and
trimeric NELL2. Model sequential receptor recruitment as a clustering
proxy, with three independent arms per trimer assumed and no inferred
turning rate. Use the existing MSI1-regulated translation product
after implicit membrane targeting. Compare COPII use and multi-bound
ligand across MSI1 pulses. Each complex retains one NELL2 trimer and
one, two or three receptors respectively.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_copii as coat
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l06_robo31 import product
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NellCluster(MatrixContact):
    source = (
        "Borrow per-arm 1/(U T) encounter and 0.5/T departure. "
        "Scale by vacant and occupied arm counts. Hold ligand "
        "trimerization stable. Ignore avidity and internalization."
    )


loaded, outbound, golgi, surface, ligand, one, two, three = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "copii_robo31", "outbound_robo31", "golgi_robo31", "surface_robo31",
        "external_nell2_trimer", "nell2_robo31_one", "nell2_robo31_two", "nell2_robo31_three",
    )
)
parts: tuple[Component, ...] = (
    coat.Budding(cargo=product, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("robo31_export_cargo"),
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("robo31_delivery"),
    Access(pool=surface).named("robo31_capture_access"),
    Access(pool=one).named("nell2_first_access"),
    Access(pool=two).named("nell2_second_access"),
    *(NellCluster(receptor=surface, matrix=prior, bound=following,
                  association=(4 - n) / (U * T), release=(0.5 * n) / T).named(f"nell2_arm_{n}")
      for n, prior, following in ((1, ligand, one), (2, one, two), (3, two, three))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
