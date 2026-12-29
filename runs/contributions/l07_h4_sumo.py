"""One SUMO1 per eligible H4 tail can recruit the shared HDAC1 pool.

R-HSA-4570496. PMID 14578449 reports E1/E2-dependent H4 conjugation
and HDAC1 association with a SUMO-H4 fusion. Extrapolate recruitment
to native conjugates as a hypothesis. No specific lysine or E3 assigned.
Track an optional acceptor subset of the existing four H4 equivalents,
independent of K20 state. No new histones are synthesized.

Precharging is upstream. UBC9 returns unloaded, and one SUMO1 remains
on either free or HDAC-associated H4 until editing. One occupied site
withdraws one HDAC1 from DNMT3A and MITR. No intrinsic activity assigned
to isolated HDAC1. Assume dissociation before effective tag removal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_cbx4_sumo import HDACCapture, hdac
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_senp import senp2
from runs.nuclear_inventory import cell, nucleus


class H4Conjugation(Component):
    source = "Assume direct transfer at 1/T at unit loaded E2 and 0.5/T editing at reference SENP2."
    substrate: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    protease: Stock = reads_amount(U)
    off = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=k * loaded * substrate,
                per_cycle=[move(1, substrate, tagged), move(1, loaded, spent)], publish_extent=True)
    edit = cycle(rate=off * protease * tagged, per_cycle=[move(1, tagged, substrate), form(1, sumo)])


class H4Capture(HDACCapture):
    source = "PMC263760 Fig 5. Borrow DNMT3A HDAC1 association 1/(U T) and 2 T residence."


site = cell.stock(nucleus, "h4_sumo_acceptor", U)
tagged = cell.stock(nucleus, "sumo1_h4", U)
bound = cell.stock(nucleus, "sumo1_h4_hdac1", U)
parts: tuple[Component, ...] = (
    H4Conjugation(substrate=site, tagged=tagged, loaded=charged, spent=free, sumo=released, protease=senp2),
    H4Capture(scaffold=tagged, partner=hdac, assembled=bound),
    RemodelerAccess(pool=tagged).named("sumo_h4_access"),
)
start: dict[Stock, Quantity] = {site: 0 * U, tagged: 0 * U, bound: 0 * U}
