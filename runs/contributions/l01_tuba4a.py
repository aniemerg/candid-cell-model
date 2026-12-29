"""An optional alpha4A-beta dimer cohort competes for the existing TTL.

Replace part of the incoming detyrosinated pulse with alpha4A at fixed
total dimers. Compare TTL occupancy, Tyr use and IFT74 cargo delivery.
Each dimer is free, TTL-bound or handed off once to the mixed pool.
Keep the alpha nucleotide bound. No second hydrolysis or VASH step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l05_ttl import active
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaFourEncounter(Component):
    source = (
        "P68366 and PMID 37379209, recombinant human alpha4A is born "
        "without terminal Tyr and is a poor tyrosination substrate. "
        "Borrow l05_ttl encounter, bypass and escape hazards. Assign "
        "the deficit to tenfold slower ligation at unit Tyr and ATP "
        "as a sensitivity case. Binding versus catalysis is unresolved. "
        "Free TTL allocation and turnover remain with l05_ttl."
    )
    enzyme: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    bypass = parameter(0.5 / T, nonnegative=True)
    escape = parameter(0.25 / T, nonnegative=True)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * enzyme * incoming,
                 per_cycle=[spend(1, incoming), move(1, enzyme, bound)])
    skip = flow(source=incoming, target=mixed, rate=bypass * incoming)
    release = cycle(rate=escape * bound,
                    per_cycle=[move(1, bound, enzyme), form(1, mixed)])
    ligate = cycle(rate=activity * bound * tyr * atp,
                   per_cycle=[move(1, bound, enzyme), form(1, mixed), spend(1, tyr),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


incoming = cell.stock(cytosol, "incoming_tuba4a_beta_dimer", U)
bound = cell.stock(cytosol, "ttl_tuba4a_beta_dimer", U)
parts: tuple[Component, ...] = (
    AlphaFourEncounter(enzyme=active, incoming=incoming, bound=bound, mixed=soluble,
                       tyr=l_tyr, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {incoming: 0 * U, bound: 0 * U}
