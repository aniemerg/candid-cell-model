"""Compare 2-O and 6-O sulfate placement with an early HS6ST1 pulse.

Follow later HS3ST4 transfer and residual Golgi PAPS. Retain one
O sulfate per IdoA-GlcNS6S site and count PAP on transfer. This
cohort remains distinct from the IdoA2S-GlcNS6S branch.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l02_hs6st3 import single
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l05_hs2st1 import heparan
from runs.protein_turnover import degradation, synthesis


class EarlySixTransfer(Sulfation):
    source = (
        "O60243 RHEA:56604 PMID 21700882. PMID 10644753 and "
        "PMC3089526 support preference for IdoA lacking 2-O sulfate. "
        "Select the corresponding human early Golgi window exclusively "
        "as a limiting case. Assume low occupancy and unit-input "
        "1/T transfer as for HS2ST1 with shared acceptor allocation "
        "from l02_hs6st3. Buffer protons."
    )


active = golgi_stock("active_hs6st1")
route = EarlySixTransfer(active=active, donor=paps, spent=pap, acceptor=heparan, product=single)
supply = synthesis(active, 0 * U / T, source="Optional early Golgi cohort.")
loss = degradation(active, 0.05 / T, source="Borrow HS6ST3 assumed 20 T residence.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}
