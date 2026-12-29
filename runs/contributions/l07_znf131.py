"""SUMO-dependent ZNF131 competition for promoter-competent ESR1.

PMID 18847501 reports interference with response-element binding and
reduced pS2/TFF1 expression. PMC3366793 finds stronger reporter repression
with SUMO1. Represent the gain as faster capture of available dimers,
a kinetic hypothesis. No direct change to the CoCoA output control.
Select the CBX4 alternative in R-HSA-3296126. Only free ZNF131 accepts
one tag from UBC9. Keep that tag through dissociation in a short pulse.

Add equal ZNF131 and active ESR1 inputs with or without CBX4 at fixed
charged E2. Both sequestered states remove one receptor dimer from
the l04_esr1 cycle. Together with the two free forms they conserve
ZNF131. The SUMO branch also competes with ESR1 licensing by PIAS1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_esr1 import esr1
from runs.contributions.l07_canonical import cbx4
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free
from runs.contributions.l10_pias1 import ReceptorLicensing
from runs.nuclear_inventory import cell, nucleus


class ZNF131Transfer(ReceptorLicensing):
    source = "R-HSA-3296126. Match PIAS1 transfer at 1/(U² T) to isolate E2 competition."


class BasalCapture(BAF45Binding):
    source = "PMID 18847501. Assume 1/(U T) association and 2 T residence."


class EnhancedCapture(Component):
    source = "PMC3366793. Assume a twofold encounter gain at unchanged release rate."
    receptor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * receptor * partner,
                 per_cycle=[spend(1, receptor), spend(1, partner), form(1, held)])
    leave = cycle(rate=release * held,
                  per_cycle=[spend(1, held), form(1, receptor), form(1, partner)])


znf = cell.stock(nucleus, "free_znf131", U)
tagged = cell.stock(nucleus, "sumo1_znf131", U)
basal = cell.stock(nucleus, "znf131_esr1", U)
enhanced = cell.stock(nucleus, "sumo1_znf131_esr1", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (znf, tagged, basal, enhanced)}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=znf).named("znf131_access"),
    RemodelerAccess(pool=esr1).named("active_esr1_access"),
    ZNF131Transfer(ligase=cbx4, precursor=znf, productive=tagged, loaded=charged, spent=free),
    BasalCapture(scaffold=esr1, partner=znf, assembled=basal),
    EnhancedCapture(receptor=esr1, partner=tagged, held=enhanced),
)
