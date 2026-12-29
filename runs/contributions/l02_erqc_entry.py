"""R-HSA-912291, PMC9982306 mammalian H2a trafficking. Select
persistently non-native ASGR2 H2a, separate from H2b assembly.
COPII-dependent segregation and COPI-dependent return within the
ER are represented by effective coat occupancy without asserting
vesicle geometry or Golgi traversal. Assume microtubules permissive.
Compare parallel H2b-containing receptor export and OS9 capture
across H2a pulses. Count one H2a in every intermediate and one
coat slot while loaded or coated. Gross transit can count repeats.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_copii as forward, l11_copi as reverse
from runs.contributions.l02_ost import Trimming, edem
from runs.contributions.l02_os9 import client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class QualityEntry(forward.Budding):
    source = "Borrow COPII 0.9/(U T) capture, 1.6/T release and 0.8/T delivery to ERQC."


class QualityReturn(reverse.CopiRetrieval):
    source = (
        "Borrow ARF1-dependent COPI retrieval at 0.5/(U² T) with "
        "the same release and transit as forward movement."
    )


peripheral, loaded, outbound, local, coated, inbound = states = tuple(
    cell.stock(cytosol, "asgr2_h2a_" + name, U) for name in (
        "peripheral_er", "copii", "to_erqc", "erqc", "copi", "to_periphery",
    )
)
parts: tuple[Component, ...] = (
    QualityEntry(cargo=peripheral, capacity=forward.free, loaded=loaded, outbound=outbound, arrived=local),
    QualityReturn(arf=reverse.active, donor=local, free=reverse.free, coated=coated,
                  inbound=inbound, destination=peripheral, recognition=0.5 / (U * U * T)),
    Access(pool=local).named("h2a_erqc_access"),
    Trimming(machinery=edem, client=local, eligible=client).named("h2a_erqc_trimming"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
