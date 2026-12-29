"""Galactose O3 is shared by chain extension and sulfation.

R03 Q9H3Q3 GO:0050694 IDA 682690. PMID 14701868 reports Galβ1-4GlcNAc
as a high-affinity acceptor in cloned GAL3ST2 assays. Assume accessible
B4GALT1 products in this Golgi cohort present that disaccharide. Sulfate
occupies the same hydroxyl needed by B3GNT2, ending extension here.
Use l02_gal3st1.Sulfation's illustrative 1/T hazard at unit PAPS and
enzyme to match B3GNT2 at unit UDP-GlcNAc. No affinity inferred in U.

With both donors available, compare GAL3ST2 activity on and off. Follow
B3GNT2 extent and PAP release. Count terminal GlcNAc, LacNAc and capped
LacNAc once each across repeated additions.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_gal3st1 import Sulfation, pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l12_lactose import modified
from runs.protein_turnover import degradation, synthesis


class LacNAcAccess(Component):
    source = "Allow both unit-input rates together before proportional limitation."
    terminal: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(terminal, capacity=ceiling * terminal, grant=proportional)


active = golgi_stock("active_gal3st2")
capped = golgi_stock("terminal_gal3s_lacnac")
allocation = LacNAcAccess(terminal=modified)
capping = Sulfation(active=active, donor=paps, spent=pap, acceptor=modified, product=capped).named("gal3st2")
supply = synthesis(active, 0.05 * U / T, source="Assume steady incorporation at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow B3GNT2 illustrative 20 T lifetime.")
parts: tuple[Component, ...] = (allocation, capping, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, capped: 0 * U}
