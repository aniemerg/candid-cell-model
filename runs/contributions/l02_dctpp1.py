"""A cytosolic dCTP cohort supplies the shared thymidylate pathway.

Q9H773 rows 687600–01 (RHEA:22636 and IDA) and 687614 (cytosol, ISS).
doi:10.1038/s41419-026-08632-1 discusses cell-state-dependent consequences
of dCTP turnover. Model only direct supply of dCMP, with no inference about
steady pools or changes in expression. Water, Mg and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_dctd import dcmp, dctp
from runs.contributions.l05_dtd1 import ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DeoxycytidineTurnover(Component):
    source = (
        "Q9H773 RHEA:22636. Assume 1/T hydrolysis at 1 U enzyme, "
        "comparable to the downstream l01_dctd rate before feedback. "
        "That module owns dCTP-dependent activation and dTTP inhibition."
    )
    hydrolase: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    split = cycle(
        rate=hydrolysis * hydrolase * triphosphate,
        per_cycle=[spend(1, triphosphate), form(1, monophosphate), form(1, diphosphate)],
        publish_extent=True,
    )


dctpp1 = cell.stock(cytosol, "active_dctpp1", U)
route = DeoxycytidineTurnover(hydrolase=dctpp1, triphosphate=dctp, monophosphate=dcmp, diphosphate=ppi)
parts: tuple[Component, ...] = (
    route,
    synthesis(dctpp1, 0.1 * U / T, source="Effective assembly balancing loss at 1 U."),
    degradation(dctpp1, 0.1 / T, source="Assumed 10 T lifetime spanning the pulse."),
)
# Vary hydrolase activity. Include dCTP with the l01_dctd pyrimidine pools.
start: dict[Stock, Quantity] = {dctpp1: 1 * U}
