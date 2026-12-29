"""AJUBA-dependent transcriptional occupancy at the shared CDH1 locus.

Q96IF1, PMID 18331720 supports Snail-family recruitment of AJUBA
corepressors in developmental models. PMID 18805794 supports nuclear
corepressor activity. Use an optional human epithelial comparison with
competent SNAI1 and permissive additional cofactors. Only resolve the
cooperative repressed state. No independent AJUBA DNA binding.

Compare CDH1 RNA and precursor arrival at fixed SNAI1 over a short
nuclear pulse. Keep existing vacant plus occupied promoter total by
counting the silent state once. Count one AJUBA and one SNAI1 per
occupied unit. No promoter supply or duplicate transcription.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions.l04_zeb2 import vacant
from runs.nuclear_inventory import cell, nucleus


class SnailCorepression(Component):
    source = (
        "Assume joint occupancy at the ZEB2 accessibility gate. "
        "Borrow ZIP recruitment at 1 T for unit partners with 2 T "
        "residence. Treat occupied promoters as silent and competing "
        "for the shared effective footprint."
    )
    factor: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    promoter: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * factor * corepressor * ac.recruitable.of(promoter, opened, closed),
                 per_cycle=[spend(1, factor), spend(1, corepressor), spend(1, promoter),
                            form(1, silent)], publish_extent=True)
    release = cycle(rate=off * silent,
                    per_cycle=[spend(1, silent), form(1, promoter), form(1, corepressor), form(1, factor)])


factor = cell.stock(nucleus, "competent_snai1", U)
corepressor = cell.stock(nucleus, "available_ajuba", U)
silent = cell.stock(nucleus, "cdh1_snai1_ajuba", U)
parts: tuple[Component, ...] = (
    SnailCorepression(factor=factor, corepressor=corepressor, promoter=vacant,
                      silent=silent, opened=ac.opened, closed=ac.closed),
)
start: dict[Stock, Quantity] = {factor: 0 * U, corepressor: 0 * U, silent: 0 * U}
