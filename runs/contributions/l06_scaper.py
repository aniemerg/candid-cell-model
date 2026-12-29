"""Q9BY12. At matched cytosolic cyclin A2 vary ER-anchored SCAPER and
compare cyclin A2 reaching the nucleus, nuclear cyclin A2-CDK2, p27
handoff to SKP2 and the cyclin left for CDK1 in the cytosol. SCAPER
keeps cyclin A2 at the ER for a while and returns it unchanged.
Each held unit is one SCAPER and one cyclin A2.

Two kinds of evidence are kept apart. Demonstrated change: where
cyclin A2 is, and with it the timing of cell-cycle entry. That is
the retention modeled here. Physical interaction only: binding of the
cyclin A2-CDK2 pair, with no change in kinase activity shown, so no
catalytic rate is altered and the held cyclin simply waits.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_fmnl2 import cyclin
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytoplasmicRetention(TransContact):
    source = (
        "PMID 17698606 (Tsang 2007, cultured human cells) SCAPER at "
        "the ER binds cyclin A2-CDK2 and not other cyclin pairs. "
        "More SCAPER lowers nuclear cyclin A2 and delays the cell "
        "cycle, and less SCAPER lowers the cytoplasmic pool. No "
        "affinity or residence time is reported. Assumed: 1:1, "
        "1/(U T) capture and 2 T residence from the borrowed contact "
        "class. The cytosolic stock of this cell is free cyclin A2, "
        "so the CDK2 partner of the held pair is not resolved, and "
        "the held cyclin joins neither CDK1 nor nuclear entry. "
        "SCAPER is also a CDK2 substrate, with no consequence "
        "assigned, which is left out and not set to zero."
    )


# Owned here: ER SCAPER and its cyclin-holding form. Cytosolic cyclin A2
# keeps its owner (l01_fmnl2) and its one policy (ccna2_outer_access).
free = cell.stock(cytosol, "er_scaper", U)
held = cell.stock(cytosol, "er_scaper_cyclin_a2", U)
parts: tuple[Component, ...] = (
    CytoplasmicRetention(receptor=free, sites=cyclin, occupied=held).named("l06_scaper_cyclin_a2_retention"),
    Access(pool=free).named("l06_scaper_free_access"),
    synthesis(free, 0 * U / T, source="Optional SCAPER supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Assume 10 T free lifetime. Held form protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
