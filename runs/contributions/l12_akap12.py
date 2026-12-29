"""PMC291823, PKA-dependent gravin association with beta2 receptor.
PMC5872362 summarizes gravin-dependent resensitization. Model the
membrane AKAP12 cohort separately from l01_gravin mitotic centrosome
input. Apply the receptor recovery mechanism to the l11_grk6 marked
subset without assigning a GRK6-specific gravin interaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l03_pkig import active
from runs.contributions.l11_grk6 import marked
from runs.contributions.l12_adrb2 import internal
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GravinRecovery(Component):
    source = (
        "Assume rapid PKA localization to prepositioned RII and use "
        "active catalytic alpha as a proxy. Count one phosphate per "
        "regulatory region, Ser696-698 and Ser772. Borrow GRK6 unit "
        "transfer and ADRB2 2 T entry scales. Lump phosphatase action "
        "on receptor and arrestin release into entry, with primed "
        "gravin reusable. Existing SNX27 return restores Gs access."
    )
    kinase: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(complex_, capacity=limit * complex_, grant=proportional)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    encounter = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    entry = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=transfer * kinase * scaffold * atp,
                  per_cycle=[move(1, scaffold, primed), move(2, atp, adp)])
    recruit = cycle(rate=encounter * primed * receptor,
                    per_cycle=[move(1, receptor, complex_), spend(1, primed)])
    release = cycle(rate=off * complex_, per_cycle=[move(1, complex_, receptor), form(1, primed)])
    recover = cycle(rate=entry * complex_,
                    per_cycle=[move(1, complex_, endosome), form(1, primed), form(1, pi)],
                    publish_extent=True)


free = cell.stock(cytosol, "membrane_gravin", U)
primed = cell.stock(cytosol, "pka_primed_membrane_gravin", U)
bound = cell.stock(cytosol, "gravin_grk6_marked_adrb2", U)
parts: tuple[Component, ...] = (
    GravinRecovery(kinase=active, scaffold=free, primed=primed, receptor=marked, complex_=bound,
                   endosome=internal, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# Compare late Gs activation under equal GRK6 pulses across gravin inputs.
# Include bound in ADRB2 and AKAP12 totals with three phosphates per pair.
start: dict[Stock, Quantity] = {free: 0 * U, primed: 0 * U, bound: 0 * U}
