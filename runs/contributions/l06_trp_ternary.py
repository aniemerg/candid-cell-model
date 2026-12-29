"""Compare eEF1B renewal at equal WARS1 and waiting ribosome input.
Count ternary in both Trp tRNA and eEF1A1 totals. One bound GTP becomes
bound GDP plus phosphate per advance. No second free nucleotide debit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l06_wars1 as trp
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l06_eef1b import inactive
from runs.contributions.l06_queuine import engaged
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TrpTernary(Component):
    source = (
        "Reactome R-HSA-156908 human cytosolic elongation, one aminoacyl "
        "tRNA per GTP-bound factor. Restrict to cognate Trp input. Assume "
        "capture matches earlier WARS1 delivery 2/(U T), release matches "
        "0.2/T GTP unloading and 3/T accessible supply as in l02_eef1a1. "
        "Lump selection, hydrolysis and incorporation into one advance."
    )
    active: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    decoded: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    capture = parameter(2 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    delivery = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * charged * active, per_cycle=[move(1, charged, bound), spend(1, active)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, charged), form(1, active)])
    advance = cycle(rate=delivery * bound * waiting,
                    per_cycle=[move(1, waiting, decoded), move(1, bound, empty),
                               form(1, recycled), form(1, phosphate)], publish_extent=True)


ternary = cell.stock(cytosol, "eef1a1_gtp_trp_trna", U)
delivery = TrpTernary(active=loaded, charged=trp.charged, bound=ternary, empty=trp.empty,
                      waiting=trp.waiting, decoded=engaged, recycled=inactive, phosphate=phosphate_c)
parts: tuple[Component, ...] = (delivery,)
start: dict[Stock, Quantity] = {ternary: 0 * U}
