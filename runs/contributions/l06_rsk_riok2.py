"""Compare ERK2 pulses at equal RIOK2 supply. Include bound phospho-RIOK2
in both pre-40S and factor balances. One ATP for marking and one for
release. Return both phosphates on release with rapid downstream reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l06_riok2 as rio
from runs.contributions.l10_dusp7 import active as erk
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RskPriming(Component):
    source = (
        "doi:10.1371/journal.pgen.1009583 human cells, RSK phosphorylates "
        "RIOK2 Ser483 and favors release. EGF is an upstream stimulus. "
        "Approximate active RSK fraction by rapid ERK2 response with "
        "0.1 U half point and permissive other activation inputs. Assume "
        "1/(U^2 T) phosphorylation, 4/T particle access and threefold "
        "release enhancement to offset the added priming delay. Lump "
        "dephosphorylation into recycling, phosphatase in excess."
    )
    competent: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(3, nonnegative=True)
    _active = competent * signal / (0.1 * U + signal)
    prime = cycle(rate=activity * _active * substrate * atp,
                  per_cycle=[move(1, substrate, marked), move(1, atp, adp)], publish_extent=True)
    release = cycle(rate=gain * rio.exit_step.release * marked * atp,
                    per_cycle=[move(1, marked, mature), form(1, factor),
                               move(1, atp, adp), form(2, pi)], publish_extent=True)


rsk = cell.stock(cytosol, "erk_responsive_rsk", U)
marked = cell.stock(cytosol, "riok2_s483p_pre40s", U)
parts: tuple[Component, ...] = (
    RskPriming(competent=rsk, signal=erk, substrate=rio.exported, marked=marked,
               mature=rio.ss.mature, factor=rio.cyt, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(rsk, 0.05 * U / T, source="Assume unit competent kinase steady pool."),
    degradation(rsk, 0.05 / T, source="Borrow RIOK2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {rsk: 1 * U, marked: 0 * U}
