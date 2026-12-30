"""Q9H2B4 RHEA:73215. PMID 27125215 human SLC26A1 in oocytes:
extracellular chloride reduces proton sensitivity by about two log
units without changing external sulfate affinity. Select sulfate
and thiosulfate exchange. Use a basolateral aliquot distinct from
the NaS1 apical sulfate source. Treat surface proton and chloride
signals as basolateral here, with no transport of either by SAT1.

Compare cytosolic PAPSS substrate at matched thiosulfate and
different chloride. Conserve sulfate and thiosulfate individually
across this carrier. Include two sulfur atoms per thiosulfate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_out
from runs.contributions.l08_slc13a1 import inside
from runs.contributions.l10_mct1 import h_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfateReturn(Component):
    source = (
        "Interpolate chloride-free and chloride-bound populations with "
        "1 U Cl midpoint and assumed 0.1 versus 10 U proton midpoints. "
        "Assume symmetric inhibition of turnover and equal volumes, "
        "1 U substrate scales, and SLC26A2 maximal rate. Buffered voltage."
    )
    carrier: Stock = reads_amount(U)
    chloride: Stock = reads_amount(U)
    protons: Stock = reads_amount(U)
    si: Stock = reads_amount(U)
    so: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    _activity = (1 * U / (1 + protons / (0.1 * U)) + chloride / (1 + protons / (10 * U))) / (1 * U + chloride)
    _rate = turnover * carrier * _activity / (1 * U + si + ti) / (1 * U + so + to)
    uptake = cycle(rate=_rate * so * ti,
                   per_cycle=[move(1, so, si), move(1, ti, to)], publish_extent=True)
    reverse = cycle(rate=_rate * si * to,
                    per_cycle=[move(1, si, so), move(1, to, ti)], publish_extent=True)


active, sulfate, thio, external = (
    cell.stock(cytosol, name, U) for name in (
        "basolateral_slc26a1", "interstitial_sulfate", "thiosulfate", "interstitial_thiosulfate",
    )
)
route = SulfateReturn(carrier=active, chloride=chloride_out, protons=h_out,
                      si=inside, so=sulfate, ti=thio, to=external)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional surface sites. Hepatocyte totals lack active fraction."),
    degradation(active, 0.05 / T, source="Borrow SLC26A2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, sulfate, thio, external)}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l08_sat1_active_access"),
    SharedDemand(pool=sulfate).named("bl_l08_sat1_sulfate_access"),
)
