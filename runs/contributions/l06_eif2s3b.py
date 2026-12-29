"""Conditional testis scenario only. Compare beta capture at equal
canonical alpha-gamma supply. Count each new trimer in ready, engaged
or spent states, including both assembly extents in the factor budget.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l06_eif2s3 import EIF2Assembly, beta, ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaBAssembly(EIF2Assembly):
    source = (
        "UniProt Q2VIR3 testis transcript evidence, inferred initiation "
        "activity GO:0003743. Conditional on functional protein. Assume "
        "preloaded alpha-gamma-B and canonical beta affinity, borrowing "
        "8/(U T) assembly from l06_eif2s3. Merge at assembled trimer. "
        "Only shared initiation spends GTP, implicit on l05_exchange. "
        "No isolated gamma hydrolysis or extra initiation event."
    )


class BetaAccess(Component):
    source = "Assume 2/T free beta access, enough for two 0.125 U partner pulses."
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    supply = share(available, capacity=ceiling * available, grant=proportional)


partner = cell.stock(cytosol, "eif2_alpha_gamma_b_gtp", U)
parts: tuple[Component, ...] = (
    BetaAccess(available=beta),
    GammaBAssembly(alpha_gamma=partner, beta=beta, trimer=ready),
)
# Closed 4 T assembly pulse. No expression inferred from transcript alone.
start: dict[Stock, Quantity] = {partner: 0 * U}
