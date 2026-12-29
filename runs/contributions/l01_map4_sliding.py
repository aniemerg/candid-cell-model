"""Cortical motor encounters with MAP4-bearing astral tracks.

PMID 21822276 reports dynein-dynactin association in human cells and
inhibition of sliding in vitro. Assume an astral subset of the shared
polymer pulse. Compare productive steps and motor return to other
dynein users at matched cortical NuMA and varying protected fraction.

Both encounters retain an entire recruited motor set and one polymer
footprint. Paused additionally retains one MAP4. Release returns the
original footprint. Count ATP work as a sliding proxy, without a
mapping to force, spindle angle or distance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_map4 import polymer, protected, atp_c, adp_c
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_numa1 import recruited
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AstralContact(TransContact):
    source = (
        "Assume 1/(U T) capture and 2 T residence on both types of "
        "track as in NuMA recruitment. Use complete sliding inhibition "
        "on the MAP4 footprint as a limiting comparison."
    )


class Sliding(Component):
    source = (
        "Assume one ATP per effective productive dynein step and "
        "1/T turnover at unit ATP. Exclude futile hydrolysis and "
        "buffer water and protons. Leave track and motor attached."
    )
    motor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    step = cycle(rate=turnover * motor * atp,
                 per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


moving = cell.stock(cytosol, "numa_dynein_astral_contact", U)
paused = cell.stock(cytosol, "numa_dynein_map4_pause", U)
parts: tuple[Component, ...] = (
    AstralContact(receptor=recruited, sites=polymer, occupied=moving).named("astral_sliding_contact"),
    AstralContact(receptor=recruited, sites=protected, occupied=paused).named("astral_map4_contact"),
    Access(pool=recruited).named("cortical_dynein_access"),
    Sliding(motor=moving, atp=atp_c, adp=adp_c, pi=phosphate_c).named("astral_sliding"),
)
start: dict[Stock, Quantity] = {moving: 0 * U, paused: 0 * U}
