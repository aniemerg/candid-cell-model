"""Q96MM7 RHEA:56604, PMIDs 12492399 and 30471091.

Follow Golgi IdoA2S-GlcNS repeats in the l05_hs2st1 cohort with one
available glucosamine C6 per modified iduronate. The second transfer
acts on a different sugar. Retain the 2-O sulfate and add one new
6-O sulfate. Each doubly O-sulfated repeat records two PAPS spent
from the unsulfated input. Exclude GlcA branches and distinguish
this optional tissue supply from universal expression.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l05_hs2st1 import modified_hs
from runs.protein_turnover import degradation, synthesis


class HeparanSixTransfer(Sulfation):
    source = (
        "Borrow HS2ST1 dilute transfer scale at unit enzyme and "
        "PAPS. Pool active splice forms for this one eligible substrate "
        "without extrapolating relative preferences. H+ buffered."
    )


active = golgi_stock("active_hs6st2")
product = golgi_stock("idoa2s_glcns6s")
parts: tuple[Component, ...] = (
    HeparanSixTransfer(active=active, donor=paps, spent=pap, acceptor=modified_hs, product=product),
    synthesis(active, 0 * U / T, source="Optional Golgi enzyme pulse only."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime as for CHST7."),
)
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U}
