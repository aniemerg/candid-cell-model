"""Allocate the shared phosphatase cohort to a second RAS partner.

CPX-25716 Description (ECO:0000353) names RAF1 Ser259. PMID 16630891
proteomics and dephosphorylation experiments support the M-Ras–SHOC2–PP1
route. Count active trimer units, with one loaded MRAS retained until
dissociation. Use l07_shoc2 enzyme supply, free loss and proportional
access. Borrow its 1 T capture at unit partner amounts, 2 T residence
and 1 T site clearance at unit complex for a neutral kinetic comparison.
No quantitative affinity ranking or downstream signaling inferred.

At fixed positive NRAS and phosphosite inputs, add a loaded MRAS pulse.
Follow complex_n displacement and total site clearance independently.
Count both bound species alongside free PPP1CA and SHOC2. The short
pulse excludes further nucleotide exchange and MRAS turnover.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_shoc2 import branch
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell

mras = cell.stock(cytosol, "mras_gtp_pulse", U)
complex_m = cell.stock(cytosol, "shoc2_mras_ppp1ca", U)
parts: tuple[Component, ...] = branch("shoc2_mras", mras, complex_m)
# Closed optional cohort, as for NRAS.
start: dict[Stock, Quantity] = {mras: 0 * U, complex_m: 0 * U}
