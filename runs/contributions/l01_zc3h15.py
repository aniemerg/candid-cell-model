"""Replace the constant free cofactor limit with optional replenishment.
Compare a decaying ZC3H15 pulse with matched replacement at equal DRG1.
l12_drg1 reads the changing free amount in its fast binding equilibrium.
Each extra GTP spent yields GDP and Pi. Keep the closed DRG1 pulse and
assume it binds a negligible fraction of the accessible ZC3H15 pool.
"""
from math import log

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_drg1 import dfrp1
from runs.protein_turnover import degradation, synthesis

# Mathieson et al. PMID 29449567 Data 2 row 5482, nondividing human
# hepatocytes. Borrow whole protein half-life for free cytosolic protein
# and the local 1 minute/T convention of l12_drg1. Whole-cell counts
# do not establish the free concentration in this compartment.
half_minutes = 60 * (33.937 + 38.477) / 2
parts: tuple[Component, ...] = (
    synthesis(dfrp1, 0 * U / T, source="Optional mature DFRP1 replacement during a pulse."),
    degradation(dfrp1, log(2) / (half_minutes * T),
                source="Assume first-order loss from hepatocyte mean half-life, PMID 29449567."),
)
start: dict[Stock, Quantity] = {}
