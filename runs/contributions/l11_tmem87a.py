"""A common conducting GolpHCat cohort changes both NCKX5 gradients.

At matched NHE8 and calcium pulses compare NCKX5 reversal and sodium
leak. Sum potassium and sodium separately across all membranes. The
two channel fluxes need not have the same sign.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_clic5 import IonPassage
from runs.contributions.l10_nak import potassium_in, sodium_in
from runs.contributions.l11_nckx5 import na, k
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiCation(IonPassage):
    source = (
        "Q8NBN3 PMID 38992057 Fig 1o heterologous current-derived "
        "K/Na permeability ratio 1.4 ± 0.1. Transfer central ratio to "
        "Golgi at fixed open fraction. Borrow CLIC5 sodium scale "
        "0.05/(U T), equal effective volumes and negligible voltage "
        "bias for permeation. Enter denotes flow to cytosol. No direct "
        "proton coupling. Use cation measurements over anion GO label."
    )


class PotassiumAccess(Component):
    source = "Borrow NHE8 1/T Golgi ion access for competition with NCKX5."
    lumen: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    access = share(lumen, capacity=limit * lumen, grant=proportional)


active = cell.stock(cytosol, "golgi_conducting_tmem87a", U)
parts: tuple[Component, ...] = (
    PotassiumAccess(lumen=k),
    GolgiCation(channel=active, inside=sodium_in, outside=na).named("golphcat_na"),
    GolgiCation(channel=active, inside=potassium_in, outside=k, passage=0.07 / (U * T)).named("golphcat_k"),
    synthesis(active, 0 * U / T, source="Optional Golgi channel pulse."),
    degradation(active, 0.1 / T, source="Borrow NCKX5 10 T mean membrane lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
