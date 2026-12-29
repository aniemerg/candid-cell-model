"""A cytosolic dCTP cohort supplies the shared thymidylate pathway.

Q9H773 rows 687600–01 (RHEA:22636 and IDA) and 687614 (cytosol, ISS).
doi:10.1038/s41419-026-08632-1 discusses cell-state-dependent consequences
of dCTP turnover. Model only direct supply of dCMP, with no inference about
steady pools or changes in expression. Water, Mg and protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_mthfr import dump
from runs.contributions.l05_dtd1 import ppi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DeoxycytidineTurnover(Component):
    source = (
        "NCBI Gene 1635, human DCTD hexamer. dCTP is both the upstream "
        "substrate and an allosteric activator of deamination. Absorb "
        "constant dTTP inhibition into the effective rate. Assume half "
        "activation at 1 U and equal 1/T hazards at 1 U enzyme and dCTP. "
        "Ignore regulatory binding depletion."
    )
    hydrolase: Stock = reads_amount(U)
    deaminase: Stock = reads_amount(U)
    triphosphate: Stock = reads_amount(U)
    monophosphate: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    uridylate: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    conversion = parameter(2 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    split = cycle(
        rate=hydrolysis * hydrolase * triphosphate,
        per_cycle=[spend(1, triphosphate), form(1, monophosphate), form(1, diphosphate)],
        publish_extent=True,
    )
    deaminate = cycle(
        rate=conversion * deaminase * monophosphate * triphosphate / (half + triphosphate),
        per_cycle=[spend(1, monophosphate), form(1, uridylate), form(1, ammonium)],
        publish_extent=True,
    )


dctpp1 = cell.stock(cytosol, "active_dctpp1", U)
dctd = cell.stock(cytosol, "active_dctd_hexamer", U)
dctp = cell.stock(cytosol, "dctp", U)
dcmp = cell.stock(cytosol, "dcmp", U)
ammonium = cell.stock(cytosol, "dctd_ammonium", U)
route = DeoxycytidineTurnover(hydrolase=dctpp1, deaminase=dctd, triphosphate=dctp,
                               monophosphate=dcmp, diphosphate=ppi, uridylate=dump, ammonium=ammonium)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(s, 0.1 * U / T, source="Effective assembly balancing loss at 1 U.")
      for s in (dctpp1, dctd)),
    *(degradation(s, 0.1 / T, source="Assumed 10 T lifetime spanning the pulse.")
      for s in (dctpp1, dctd)),
)
# Compare dTMP at fixed positive serine and dCTP pulses with different
# hydrolase amounts. dCTP + dCMP + deamination extent counts the pulse.
start: dict[Stock, Quantity] = {
    dctpp1: 1 * U, dctd: 1 * U, dctp: 0 * U, dcmp: 0 * U, ammonium: 0 * U,
}
