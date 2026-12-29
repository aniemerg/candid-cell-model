"""P21912 RHEA:40523. Human complex II with ubiquinone,
PMC10161127. Count one Fe-S-loaded SDHB, one flavinylated
SDHA and one heme-containing SDHC:D anchor per working complex.
Select the aerobic forward limb and omit internal redox delays.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_tmlhe import succinate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import ubiquinone, ubiquinol
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SuccinateEntry(Component):
    source = (
        "Assume preloaded cofactors and one assembly per T at unit "
        "subunits. Use the same dilute flux as complex I per unit "
        "substrate, enzyme and Q. No direct proton pumping. Allocate "
        "matrix succinate together with citrate exchange at 2/T."
    )
    flavin: Stock = reads_amount(U)
    relay: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    qh2: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    join = cycle(
        rate=assembly * flavin * relay * membrane,
        per_cycle=[spend(1, flavin), spend(1, relay), spend(1, membrane), form(1, active)],
        publish_extent=True,
    )
    oxidize = cycle(
        rate=activity * active * substrate * q,
        per_cycle=[move(1, substrate, product), move(1, q, qh2)], publish_extent=True,
    )


sdha, sdhb, anchor, active, fumarate = (
    cell.stock(matrix, name, U) for name in (
        "flavinylated_sdha", "fes_loaded_sdhb", "heme_sdhc_sdhd", "active_complex_ii", "fumarate",
    )
)
route = SuccinateEntry(flavin=sdha, relay=sdhb, membrane=anchor, active=active, substrate=succinate,
                       product=fumarate, q=ubiquinone, qh2=ubiquinol)
# PMID 29449567 Data 2 row 4252 nondividing human hepatocytes.
# Borrow SDHB half-life mean 206.305 and 207.316 h for intact
# complex retirement at 10 min/T. Closed assembly precursor pulse.
loss = 0.693147 / (206.8105 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=succinate).named("matrix_succinate_access"),
    degradation(active, loss, source="Retire intact II at SDHB proxy rate."),
)
# Vary SDHB at matched SUCLA2 flux. Each fumarate delivered means
# one Q reduced for III and one less succinate for citrate exchange.
start: dict[Stock, Quantity] = {
    sdha: 1 * U, sdhb: 0 * U, anchor: 1 * U, active: 0 * U, fumarate: 0 * U,
}
