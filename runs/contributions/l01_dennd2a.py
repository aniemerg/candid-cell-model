"""Q9ULE3, PMID 20937701. In vitro Rab9 exchange and cellular MPR
traffic motivate a DENND2A-limited case. Compare GCC185 recruitment
and MPR reuse at fixed carrier and GTP pulses across GEF abundance.
Only l09_rab9a restores the carrier, retaining GTP and releasing
one GDP. This component limits its existing demand without a second
nucleotide exchange or new receptor supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs import expression_sources
from runs.contributions.l09_rab9a import paused, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RabNineExchangeLimit(Component):
    source = (
        "Assume molecular access to GDP-Rab9A after TIP47 removal. "
        "Set catalytic capacity to the prior 0.4/T exchange at 1 U "
        "active GEF and 1 U GTP. Treat that earlier rate as the maximum "
        "request at excess GEF. No inference of exclusive specificity."
    )
    enzyme: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    access = share(carrier, capacity=activity * enzyme * carrier * donor, grant=proportional)


enzyme = cell.stock(cytosol, "active_dennd2a", U)
parts: tuple[Component, ...] = (
    RabNineExchangeLimit(enzyme=enzyme, carrier=paused, donor=gtp),
    synthesis(enzyme, 0.05 * U / T, source="Assume balanced input at the prior reference capacity."),
    degradation(enzyme, 0.05 / T, source="Assume 20 T active lifetime as for TRAPPII."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U}


# DENND2A (UniProt Q9ULE3, GO:0005085) supplies the cytosol pool read by
# RabNineExchangeLimit.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "DENND2A", enzyme, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
