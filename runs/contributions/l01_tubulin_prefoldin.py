"""Divert prefoldin from ACTB during a pulse of newly made tubulin.

Compare ACTB capture and dimer supply to IFT74 with and without a
balanced tubulin pulse. Put these chains only in the nascent stocks,
leaving l12_tubulin_cct's handoff-ready inputs empty. Count each loaded
carrier and each docked species toward prefoldin, and each docked species
toward CCT. Each transfer retains one chain and frees one prefoldin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_folding import cct, pfd, handling
from runs.contributions.l12_tubulin_cct import alpha, beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TubulinHandoff(Component):
    source = (
        "R-HSA-389970 and PMID 10209023. Track one alpha or beta chain "
        "per prefoldin and ADP-CCT slot. Assume capture of an available "
        "nascent chain in 1 T at unit carrier, docking at the ACTB handoff "
        "scale and completion in 1 T. No chain release before transfer "
        "during this pulse. ATP use follows in l12_tubulin_cct."
    )
    carrier: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * chain * carrier,
                 per_cycle=[spend(1, chain), spend(1, carrier), form(1, loaded)])
    dock = cycle(rate=handling.transfer * loaded * slot,
                 per_cycle=[spend(1, loaded), spend(1, slot), form(1, docked)])
    transfer = cycle(rate=release * docked,
                     per_cycle=[spend(1, docked), form(1, carrier), form(1, waiting)], publish_extent=True)


class PrefoldinAccess(Component):
    source = "Allow one nominal capture per T for each of three chain classes."
    available: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)


def handoff(name, destination):
    return TubulinHandoff(
        carrier=pfd, slot=cct, waiting=destination,
        chain=cell.stock(cytosol, name + "_tubulin_nascent", U),
        loaded=cell.stock(cytosol, name + "_tubulin_prefoldin", U),
        docked=cell.stock(cytosol, name + "_tubulin_prefoldin_cct", U),
    ).named(name + "_tubulin_handoff")


routes = (handoff("alpha", alpha.waiting), handoff("beta", beta.waiting))
parts: tuple[Component, ...] = (*routes, PrefoldinAccess(available=pfd))
start: dict[Stock, Quantity] = {
    stock: 0 * U for route in routes for stock in (route.chain, route.loaded, route.docked)
}
