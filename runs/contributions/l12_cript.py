"""Q9P021, PMID 33509932, PDB 7DVQ. CRIPT stabilizes U12 snRNP
in activated human minor spliceosomes. Model an explicit occupancy
subset of the l04_minor_preb RNA, retaining its early snRNP recovery
convention. No second withdrawal of U12. Existing direct priming
represents unresolved background. Assume CRIPT returns on priming.

At matched activated input compare primed and later joined RNA for
different CRIPT pulses. Captured contains one RNA and one CRIPT.
Use the shared DHX16 catalyst and spend ATP only at successful
priming. No inference about transcript-specific splice choice.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_minor_preb import activated
from runs.contributions.l04_minor_activation import competent
from runs.contributions.l04_priming import dhx16
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


class StabilizedParticle(Component):
    source = __doc__
    factor: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Assume capture competing with unit-input direct priming at 0.1 U
    # CRIPT (recognition-factor scale). Borrow the 0.5 T remodeling
    # interval from minor C at unit partners for the stabilized subset.
    limit = parameter(2 / T, nonnegative=True)
    access = share(rna, capacity=limit * rna, grant=proportional)
    bind = parameter(10 / (U * T), nonnegative=True)
    remodel = parameter(2 / (U * U * T), nonnegative=True)
    stabilize = cycle(rate=bind * factor * rna,
                      per_cycle=[move(1, rna, captured), spend(1, factor)])
    prime = cycle(rate=remodel * enzyme * captured * atp,
                  per_cycle=[move(1, captured, primed), move(1, atp, adp),
                             form(1, pi), form(1, factor)], publish_extent=True)


factor = cell.stock(nucleus, "available_cript", U)
captured = cell.stock(nucleus, "minor_activated_cript_rna", U)
parts: tuple[Component, ...] = (
    StabilizedParticle(factor=factor, rna=activated, captured=captured, enzyme=dhx16,
                       primed=competent, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {factor: 0 * U, captured: 0 * U}
