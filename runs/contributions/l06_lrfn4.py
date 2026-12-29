"""Q6PJG9 (LRFN4, SALM3). The existing SALM modules take surface LRFN4
as a set amount. Give it a finite supply: newly made LRFN4 leaves the
ER on shared COPII capacity, passes the Golgi and reaches the surface
pool that l12_salm_dlg4 pairs with DLG4, and surface LRFN4 is lost at
a first-order rate. Vary the ER input and compare free DLG4, NR2B
retention on DLG4, SALM3 pairs for the PTP sigma bridge (l01_salm3)
and COPII capacity left for other cargo. Only free surface LRFN4 is
lost here, so DLG4-held and bridged forms outlast it.

No LRFN4 trafficking or turnover rate is measured. The route is the
generic one for a single-pass type I membrane glycoprotein, and every
rate is borrowed from the shared coat classes or assumed.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_copii as coat
from runs.contributions.l12_salm_dlg4 import three
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Lrfn4Export(coat.Budding):
    source = (
        "UniProt Q6PJG9, single-pass type I membrane protein with "
        "N-linked glycosylation. PMID 16828986 (Morimura 2006) Lrfn "
        "family proteins are glycosylated and bind PSD-95 by the "
        "C-terminal tail, as recalled and not re-read here. Borrowed: "
        "COPII capture 0.9/(U T), release 1.6/T and transit 0.8/T "
        "from the coat class. One capacity unit per cargo unit."
    )


class Lrfn4Dispatch(coat.SurfaceDelivery):
    source = (
        "Borrowed 0.5/T Golgi dispatch. Assumed: all arrivals join "
        "the free surface pool before any DLG4 or cis contact."
    )


# Owned here: the three pre-surface forms. Surface LRFN4 keeps its owner
# (l12_salm_dlg4) and its one policy (salm3_surface_access in l01_salm4).
er, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, label, U)
    for label in ("er_lrfn4", "copii_lrfn4", "golgi_bound_lrfn4", "golgi_lrfn4")
)
parts: tuple[Component, ...] = (
    Lrfn4Export(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                arrived=golgi).named("l06_lrfn4_export"),
    Lrfn4Dispatch(arrived=golgi, exposed=three).named("l06_lrfn4_dispatch"),
    synthesis(er, 0 * U / T, source="Optional LRFN4 supply into the ER. No Translation makes it yet."),
    degradation(three, 0.05 / T, source=(
        "Assume 20 T free surface lifetime. Absorbs uptake and "
        "lysosomal loss. DLG4-held and bridged forms protected."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
