"""A cytosolic dCTP cohort supplies the shared thymidylate pathway.

Q9H773 rows 687600–01 (RHEA:22636 and IDA) and 687614 (cytosol, ISS).
doi:10.1038/s41419-026-08632-1 discusses cell-state-dependent consequences
of dCTP turnover. Model only direct supply of dCMP, with no inference about
steady pools or changes in expression. Water, Mg and protons buffered.
"""
from runs.oligomerization import homomer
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
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # DCTPP1 Q9H773, human apparent Km 47.6 uM for dCTP, PMID 24467396.
    # Assume 10 micromolar per U for dctp. Retain the original low-substrate slope.
    apparent_dctpp1_triphosphate = parameter(4.76 * U, within=(1e-8, 100000))
    split = cycle(
        rate=(hydrolysis * hydrolase * triphosphate)
                 * apparent_dctpp1_triphosphate / (apparent_dctpp1_triphosphate + triphosphate),
        per_cycle=[spend(1, triphosphate), form(1, monophosphate), form(1, diphosphate)],
        publish_extent=True,
    )


dctpp1 = cell.stock(cytosol, "active_dctpp1", U)
route = DeoxycytidineTurnover(hydrolase=dctpp1, triphosphate=dctp, monophosphate=dcmp, diphosphate=ppi)
# DCTPP1 forms a 4-chain enzyme. Mature DCTPP1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
dctpp1_assembly = homomer(
    "DCTPP1", cytosol, dctpp1, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB Q9H773 (DCTPP1), RHEA:22636, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(dctpp1_assembly.chain, 0.1 * U / T, source="Effective assembly balancing loss at 1 U."),
    degradation(dctpp1, 0.1 / T, source="Assumed 10 T lifetime spanning the pulse."),
)
# Vary hydrolase activity. Include dCTP with the l01_dctd pyrimidine pools.
start: dict[Stock, Quantity] = {dctpp1: 1 * U}
parts = (*parts, *dctpp1_assembly.parts)
start.update(dctpp1_assembly.start)
