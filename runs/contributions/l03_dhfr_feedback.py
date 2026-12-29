"""GP-P00374-0000900. DHFR holds its own message and DHF or NADPH lets go.

PMID 8490020 (Chu et al. 1993, abstract read; recombinant human DHFR
and its mRNA in vitro): DHFR protein binds DHFR mRNA specifically and
added DHFR inhibits translation of that mRNA in a reticulocyte lysate.
Dihydrofolate, NADPH or methotrexate represses the binding.

l05_dhfr was supplied at a fixed rate, so nothing could change the
amount of DHFR. Here a DHFR message is supplied, translated on the
shared ribosomes of the translation module and shortened by the shared
decay. DHFR with an empty active site takes up a message and keeps it
from ribosomes. Substrate-loaded DHFR does not.

Another component sees a loop. TYMS activity raises dihydrofolate,
which fills DHFR, frees message and raises DHFR synthesis and THF
return to SHMT1. Falling NADPH does the opposite, on top of slowing
the reduction itself. The loop also draws on free ribosomes. The two
ligands are read here and not consumed. Binding was shown in vitro;
its size in a living human cell is unknown.

DHFR is counted free plus once per held message. Messages supplied
equal translatable plus held plus shortened plus cleared. Promoter
control of DHFR through SP3 in l07_sp3_sumo is not joined to this
supply yet. Implemented, not executed.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions import translation as tr
from runs.contributions.l01_mthfr import dhf
from runs.contributions.l05_dhfr import active
from runs.contributions.l05_txnrd1 import nadph
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MessageSupply(Component):
    source = (
        "Effective transcription, processing and export of DHFR mRNA. "
        "Chosen, not measured. 0.0175 U/T holds 0.05 U translatable and "
        "0.02 U held message at 1 U DHFR, 1 U NADPH and no DHF, which "
        "gives the 0.05 U/T DHFR output l05_dhfr used before at 1 U "
        "free ribosomes."
    )
    message: Stock = reads_amount(U)
    rate = parameter(0.0175 * U / T, nonnegative=True)
    supply = flow(source=external("implicit_nucleotides"), target=message,
                  rate=rate, publish_total=True)


class MessageHolding(Component):
    source = (
        "PMID 8490020, qualitative. No affinity taken from it. Assumed: "
        "one DHFR per message, 1/(U T) capture by the ligand-free "
        "fraction, 1/T release, and 1 U midpoints for DHF and NADPH as "
        "independent competitors. A held message is shortened at the "
        "same 0.25/T as a free one and then returns its DHFR, so "
        "holding stops translation without storing message."
    )
    factor: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    folate: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    shortening = parameter(0.25 / T, nonnegative=True)
    _empty = (1 * U) / (1 * U + folate + cofactor)
    capture = cycle(rate=binding * factor * _empty * message,
                    per_cycle=[move(1, message, held), spend(1, factor)], publish_extent=True)
    leave = cycle(rate=release * held,
                  per_cycle=[move(1, held, message), form(1, factor)])
    retire = cycle(rate=shortening * held,
                   per_cycle=[move(1, held, inactive), form(1, factor)])


message, inactive, engaged, held = (
    cell.stock(cytosol, "dhfr_" + name, U) for name in ("mrna", "inactive_mrna", "ribosomes", "mrna_bound_dhfr")
)
parts: tuple[Component, ...] = (
    MessageSupply(message=message).named("l03_dhfr_message_supply"),
    MessageHolding(factor=active, message=message, held=held, inactive=inactive,
                   folate=dhf, cofactor=nadph).named("l03_dhfr_message_holding"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=active).named("l03_translate_dhfr"),
    tr.MessageDecay(message=message, inactive=inactive).named("l03_dhfr_message_decay"),
    Access(pool=message).named("l03_dhfr_message_access"),
    Access(pool=held).named("l03_dhfr_held_message_access"),
)
# Rest point as in MessageSupply: capture 0.5 * 0.05 = 0.025 U/T equals
# (1 + 0.25) * 0.02 U/T. Shortened message rests at 0.0175 / 0.5 U.
# Cytosolic NADPH starts empty in l05_txnrd1 and is filled by other
# modules. Until then DHFR is all ligand-free, holds more message and is
# made about a fifth more slowly than at this rest point.
# Illustrative: pulse dUMP and compare DHFR, DHF and THF with holding
# switched off by zero capture.
start: dict[Stock, Quantity] = {
    message: 0.05 * U, held: 0.02 * U, inactive: 0.035 * U, engaged: 0.05 * U,
}
