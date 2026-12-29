"""MAR02544. Compare ACSL4 recapture of EPA from ACOT1 and CES1
with and without active ALOX5. One O2 per diverted C20 chain,
two GSH per 5-HEPE made available to DHRS7. No further peroxide
branch represented here.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_epa import acid
from runs.contributions.l06_alox15 import FreeLinoleate, oxygen, gpx1, gsh, gssg
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dhrs7_hepe import hepe
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EpaOxygenation(FreeLinoleate):
    source = (
        "Human-GEM MAR02544 P09917. Assume activated iron-loaded sites "
        "with free acid access. Borrow l06_alox15 dilute 0.5/(U² T) "
        "oxygenation and 0.15/(U² T) GPX1 reduction coefficients from "
        "linoleate. PMC9827380 supports GPX1 on free lipid peroxides, "
        "not a measured HpEPE rate. Buffer water."
    )


active = cell.stock(cytosol, "active_alox5", U)
hpepe = cell.stock(cytosol, "5s_hpepe", U)
parts: tuple[Component, ...] = (
    EpaOxygenation(enzyme=active, gas=oxygen, substrate=acid, peroxide=hpepe,
                   alcohol=hepe, reductase=gpx1, reduced=gsh, oxidized=gssg),
    Access(pool=acid).named("cytosolic_free_epa_access"),
    synthesis(active, 0 * U / T, source="Conditional ALOX5 expression and activation."),
    degradation(active, 0.05 / T, source="Borrow 20 T ALOX15 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, hpepe: 0 * U}
