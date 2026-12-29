"""R-HSA-446194, human Q5I7T1. ALG10B adds the terminal alpha1,2
glucose to luminal Glc2Man9GlcNAc2-PP-Dol. Treat as an alternative
to ALG10. Use existing MPDU1-dependent Dol-P-Glc availability and
return one Dol-P per newly mature OST donor. The original glycan
carrier stays with the product until transfer.

Assume equal catalytic coefficients to isolate isoform supply. At
fixed ALG10 and Dol-P-Glc compare mature donor with terminal transfer
and the upstream ALG8 extent. Keep additional ALG10B optional.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l02_alg5 import LuminalDonorUse, inside, second
from runs.contributions.l02_alg9 import mpdu1
from runs.contributions.l02_dolichol import dol_p
from runs.contributions.l02_ost import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminalAcceptorAccess(Component):
    source = "Assume two diglucosylated pools/T shared proportionally between terminal enzymes."
    acceptor: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=limit * acceptor, grant=proportional)


active = cell.stock(cytosol, "er_active_alg10b", U)
route = LuminalDonorUse(regulator=mpdu1, active=active, donor=inside, carrier=dol_p,
                        target_site=second, product=donor).named("alg10b_third")
parts: tuple[Component, ...] = (
    TerminalAcceptorAccess(acceptor=second), route,
    synthesis(active, 0 * U / T, source="Optional ER insertion beyond ALG10 baseline."),
    degradation(active, 0.1 / T, source="Borrow ALG10 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
