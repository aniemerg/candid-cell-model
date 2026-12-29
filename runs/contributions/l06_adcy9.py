"""Vary full-length AC9 independently of receptor-driven cyclase.
Compare basal PKA occupancy and PDE recovery at matched Gs. Count
one PPi per added cAMP. Do not include AC9 in the Gs-sensitive cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l12_adcy3 import SensoryCyclase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasalAc9(SensoryCyclase):
    source = (
        "O60503 RHEA:15389, PMC9873982 human AC9 cellular cAMP assays "
        "support C-terminal stimulation of basal activity and limited "
        "Gs responsiveness. Approximate the intact isoform as independent "
        "of Gs over this interval. Borrow ADCY3 ATP midpoint 1 U and "
        "assume basal 0.1/T, a tenth of stimulated ADCY3, with Mg buffered "
        "and rapid cytosolic mixing. No ciliary contribution."
    )


active = cell.stock(cytosol, "surface_full_length_adcy9", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U/T, source="Optional full-length surface AC9 supply."),
    degradation(active, 0.05/T, source="Borrow 20 T membrane cyclase lifetime."),
    BasalAc9(enzyme=active, atp=atp_c, cyclic=camp, released=ppi, turnover=0.1/T),
)
start: dict[Stock, Quantity] = {active: 0 * U}
