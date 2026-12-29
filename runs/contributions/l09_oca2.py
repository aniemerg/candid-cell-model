"""OCA2-dependent chloride passage in an optional melanosome cohort.

Q04671 RHEA:29823. PMID 25513726, skin and eye melanosome
electrophysiology, supports a chloride-selective conductance.
Supply inserted sites and a lumen chloride pulse. Compare the
net flux (enter minus leave) and NKCC1 response at matched external
salts. Count lumen, cytosol and all other connected chloride pools.
No fixed H+ stoichiometry, voltage change or pigment output inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_clic5 import IonPassage
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_bloc3 import melanosome
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MelanosomeExchange(IonPassage):
    source = (
        "PMID 25513726. Assume fixed near-zero voltage, equal effective "
        "sampled volumes on each side of the membrane and constant open "
        "fraction. Borrow the CLIC5 0.05/(U T) permeability solely for "
        "chloride. Enter denotes release into cytosol."
    )


active = cell.stock(melanosome, "active_oca2", U)
chloride = cell.stock(melanosome, "chloride", U)
exchange = MelanosomeExchange(channel=active, inside=chloride_in, outside=chloride)
parts: tuple[Component, ...] = (
    exchange,
    synthesis(active, 0 * U / T, source="Optional preinserted channel cohort only."),
    degradation(active, 0.1 / T, source="Borrow lysosomal ClC-7 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, chloride: 0 * U}
