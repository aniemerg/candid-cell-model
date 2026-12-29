"""PMID 17938248, centromeric phospho-MCAK localization in human
mitotic cells. PMC3826647, phosphorylated Bod1 inhibits PP2A-B56.
Model the post-envelope-breakdown interval, assuming accessible nuclear
B56 alpha samples centromeres. Use the existing composite Aurora mark
as a localization proxy, without equating it to a particular residue.
B56-dependent reset here is a lumped hypothesis, not a direct substrate
assignment. Compare available KIF18B partner and tubulin return for
equal motor pulses with or without active Bod1. Count occupied inhibitor
once toward Bod1 and B56 holoenzyme, localized motor once toward MCAK
and one phosphate until hydrolysis. No separate motor synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_kif2c import marked, partner
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_b56a import holo
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Bod1Capture(BAF45Binding):
    source = (
        "Assume one active phospho-Bod1 per inhibited holoenzyme, "
        "1/(U T) association and 0.5/T dissociation in a closed pulse."
    )


class CentromereResidence(Component):
    source = (
        "Assume excess inner centromere sites and mean 1 T search. "
        "Borrow l09_b56a 1/(U T) effective hydrolysis. Pool reset "
        "with rapid return via kinetochore to mobile KIF2C. Water buffered."
    )
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    reset = parameter(1 / (U * T), nonnegative=True)
    localize = flow(source=mobile, target=local, rate=arrival * mobile, publish_total=True)
    return_motor = cycle(rate=reset * enzyme * local,
                         per_cycle=[move(1, local, motor), form(1, pi)], publish_extent=True)


active = cell.stock(nucleus, "kinetochore_phospho_bod1", U)
inhibited = cell.stock(nucleus, "bod1_pp2a_b56alpha", U)
local = cell.stock(cytosol, "centromeric_phospho_kif2c", U)
parts: tuple[Component, ...] = (
    Bod1Capture(scaffold=holo, partner=active, assembled=inhibited),
    CentromereResidence(mobile=marked, local=local, enzyme=holo, motor=partner, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {active: 0 * U, inhibited: 0 * U, local: 0 * U}
