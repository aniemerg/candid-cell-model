"""Q6ZMR3 RHEA:23444. PMID 18351441 observed NADH-dependent
pyruvate reduction by recombinant GST-LDHAL6A, cytosolic localization
in COS7 and testis expression in the human tissue panel. Model only
an optional active pulse. Borrow the A4 exchange law and tetramer
assumption as a comparison, including its 53.91 and 16.38 micromolar
substrate scales at 53.91 micromolar/U. These are LDHA proxies.
Retain the shared buffered oxidation ratio 1.11e-4 (l06_ldh4).
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_ldha import HomotetramerExchange
from runs.contributions.l06_ldh4 import lactate, nad, nadh
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active = cell.stock(cytosol, "active_ldhal6a", U)
parts: tuple[Component, ...] = (
    HomotetramerExchange(active=active, pyr=pyruvate, lac=lactate,
                         oxidized=nad, reduced=nadh).named("ldhal6a_exchange"),
    synthesis(active, 0 * U / T, source="Optional tissue-specific pulse only."),
    degradation(active, 0.05 / T, source="Borrow 20 T LDHA lifetime."),
)
# Vary active pulse at fixed pyruvate and follow MPC delivery.
# Net lactate gain matches pyruvate and NADH spent on this route.
start: dict[Stock, Quantity] = {active: 0 * U}
