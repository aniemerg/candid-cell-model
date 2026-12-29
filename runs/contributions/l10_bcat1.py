"""Reversible leucine diversion before LAT2 cargo completion.

Use an equal positive message pulse at different BCAT1 supplies. Competition
depends on both 2-oxoglutarate availability and return from ketoisocaproate.
Each direction conserves the leucine carbon skeleton and exchanges one amino
group. The leucine pool also enters the existing GATOR1 sensor.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l11_lat2 import leucine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LeucineTransamination(Component):
    source = (
        "R03 P54687 GO:0052654 ISS 308394–5, RHEA:18321 and cytosol TAS "
        "308415–6. Recombinant human cytosolic BCAT, PMCID PMC13191307 "
        "steady-state assays, supports leucine plus 2-oxoglutarate as a "
        "substrate pair. Pool PLP-loaded enzyme and ignore competing amino "
        "acids. Assume dilute substrates, symmetric coefficients and a 2 T "
        "forward wait at unit cosubstrate and active enzyme."
    )
    active: Stock = reads_amount(U)
    leu: Stock = reads_amount(U)
    oxoglutarate: Stock = reads_amount(U)
    kic: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    forward = parameter(0.5 / (U * U * T), nonnegative=True)
    reverse = parameter(0.5 / (U * U * T), nonnegative=True)
    divert = cycle(
        rate=forward * active * leu * oxoglutarate,
        per_cycle=[spend(1, leu), spend(1, oxoglutarate), form(1, kic), form(1, glu)],
        publish_extent=True,
    )
    restore = cycle(
        rate=reverse * active * kic * glu,
        per_cycle=[spend(1, kic), spend(1, glu), form(1, leu), form(1, oxoglutarate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_bcat1", U)
kic = cell.stock(cytosol, "alpha_ketoisocaproate", U)
transfer = LeucineTransamination(active=active, leu=leucine, oxoglutarate=keto, kic=kic, glu=glutamate)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced PLP-loaded supply at unit enzyme.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime as for cytosolic PHGDH.")
parts: tuple[Component, ...] = (transfer, supply, loss)
# One synthetic active unit. No pre-existing ketoacid in this labeled cohort.
start: dict[Stock, Quantity] = {active: 1 * U, kic: 0 * U}
