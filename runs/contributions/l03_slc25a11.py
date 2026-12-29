"""Q02978 RHEA:71587 PMID 25637873 and 38937634. Select
electroneutral exchange of two dianions across inner membrane.
Rapid cytosol to IMS equilibration as in SLC25A1. Follow both
directions without a separate uncoupling conductance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l03_slc25a1 import malate_c, malate_m
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DicarboxylateExchange(Component):
    source = (
        "Assume equal effective volumes and symmetric competition "
        "at each face with 1 U apparent midpoints. Choose one swap "
        "per T per carrier at saturation. No net exchange at equal "
        "malate to oxoglutarate ratios. Gross fluxes still use the "
        "same finite substrate pools as SLC25A1 and transaminases."
    )
    carrier: Stock = reads_amount(U)
    mal_c: Stock = reads_amount(U)
    mal_m: Stock = reads_amount(U)
    counter_c: Stock = reads_amount(U)
    counter_m: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * carrier / (1 * U + mal_c + counter_c) / (1 * U + mal_m + counter_m)
    import_malate = cycle(
        rate=_scale * mal_c * counter_m,
        per_cycle=[move(1, mal_c, mal_m), move(1, counter_m, counter_c)], publish_extent=True,
    )
    export_malate = cycle(
        rate=_scale * mal_m * counter_c,
        per_cycle=[move(1, mal_m, mal_c), move(1, counter_c, counter_m)], publish_extent=True,
    )


active = cell.stock(matrix, "inserted_slc25a11", U)
route = DicarboxylateExchange(carrier=active, mal_c=malate_c, mal_m=malate_m,
                             counter_c=keto, counter_m=alpha_ketoglutarate)
# PMID 29449567 Data 2 row 4396, human nondividing hepatocyte
# half-life mean of 320.783 and 307.78 h. Apply to inserted
# carrier under a local 10 min/T time convention.
loss = 0.693147 / (314.2815 * 6 * T)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional inserted carrier cohort."),
    degradation(active, loss, source="Hepatocyte turnover proxy above."),
)
# Compare unit carrier to absence with matrix oxoglutarate and
# cytosolic malate. MDH2 gains one substrate per keto acid exported.
start: dict[Stock, Quantity] = {active: 0 * U}
