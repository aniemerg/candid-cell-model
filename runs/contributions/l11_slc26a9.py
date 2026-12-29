"""Constitutive epithelial chloride permeability during CFTR uptake.

In the polarized airway cohort follow net chloride exchange and NKCC1
after LMTK2 removes surface CFTR. Sum bath and cytosolic chloride plus
any organelle transfers. No paired ATP hydrolysis or bicarbonate flux.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_clic5 import IonPassage
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BasalAirwayConductance(IonPassage):
    source = (
        "Q7LBE3 RHEA:29823, PMID 21809345 polarized CFTR-expressing "
        "airway epithelial cells support basal chloride conductance. "
        "Assume already delivered isoforms remain conducting over the "
        "CFTR internalization pulse. Borrow CLIC5 permeability 0.05/(U T) "
        "at zero voltage, equal effective volumes. No direct gating "
        "interaction inferred from expression dependence."
    )


active = cell.stock(cytosol, "apical_active_slc26a9", U)
parts: tuple[Component, ...] = (
    BasalAirwayConductance(channel=active, inside=chloride_in, outside=chloride_out),
    synthesis(active, 0 * U / T, source="Optional polarized airway membrane pulse."),
    degradation(active, 0.1 / T, source="Assume 10 T mean membrane lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
