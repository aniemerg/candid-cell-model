"""At fixed waiting cohort vary existing IARS1 and compare competing
Trp capture. Include occupied, accommodated, ready, moving and terminal
complexes in ribosome and tRNA totals. Only occupied still carries eEF1A.
Include moving and spent eEF2 in the eEF2 total. Count one GTP retained
in moving, and one GDP retained in spent eEF2 until nucleotide release.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_iars1 import bound, free
from runs.contributions.l06_eef1b import inactive
from runs.contributions import l06_eef2 as e, l06_queuine as q, translation as tr
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IleDelivery(Component):
    source = (
        "P41252 RHEA:11060 and PMID 8052601 support cytosolic charging. "
        "Use that charged product after eEF1A1-GTP capture (R-HSA-156908). "
        "R-HSA-156907 tracks one 80S:aa-tRNA:mRNA:eEF1A:GTP before "
        "hydrolysis. Assume a 1 T dwell before factor release. "
        "Borrow 1/T capture at "
        "0.5 U partner and 3/T mobilization including ternary dissociation. "
        "No inference about amino acid selection or error rates."
    )
    ternary: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    translocating: Stock = reads_amount(U)
    accommodated: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    inactive_factor: Stock = reads_amount(U)
    terminal: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(ternary, capacity=ceiling * ternary, grant=proportional)
    delivery = parameter(2 / (U * T), nonnegative=True)
    decoding = parameter(1 / T, nonnegative=True)
    encounter = cycle(rate=delivery * ternary * waiting,
                      per_cycle=[move(1, waiting, occupied), spend(1, ternary)], publish_extent=True)
    advance = cycle(rate=decoding * occupied,
                    per_cycle=[move(1, occupied, accommodated),
                               form(1, spent), form(1, phosphate)], publish_extent=True)


    # Reactome 99 R-HSA-156912. One intact 80S catalyzes transfer
    # from the implicit P carrier to the accommodated Ile carrier.
    # Retain both tRNAs through transfer, buffering the prior carrier
    # throughout. Only the final translocation and rapid termination
    # return tracked tRNA-Ile. Borrow l06_eef2 turnover only.
    transfer_rate = parameter(1 / T, nonnegative=True)
    transfer = cycle(rate=transfer_rate * accommodated,
                     per_cycle=[move(1, accommodated, translocating)], publish_extent=True)
    # R-HSA-156915. Treat accessible factor as rapidly nucleotide-free
    # before GTP capture. Resolve A to P and P to E movement together.
    # Borrow eEF2 capture at 1 U GTP, assume 1 T for GDP release and
    # another 1 T for pooled termination with release factors buffered.
    binding = parameter(4 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    termination = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=binding * donor * factor * translocating,
                    per_cycle=[move(1, translocating, moving), spend(1, factor), spend(1, donor)])
    shift = cycle(rate=e.step.turnover * moving,
                  per_cycle=[move(1, moving, terminal), form(1, inactive_factor), form(1, phosphate)],
                  publish_extent=True)
    reset = cycle(rate=exchange * inactive_factor,
                  per_cycle=[move(1, inactive_factor, factor), form(1, released)])
    finish = cycle(rate=termination * terminal,
                   per_cycle=[move(1, terminal, recycled), form(1, empty), form(1, product)],
                   publish_extent=True)


waiting, occupied, accommodated, ready, moving = (
    cell.stock(cytosol, name, U) for name in (
        "isoleucine_waiting_80s", "ile_trna_eef1a_gtp_80s", "ile_trna_accommodated_80s",
        "peptidyl_ile_trna_pretranslocation", "eef2_peptidyl_ile_trna_80s",
    )
)
spent_factor = cell.stock(cytosol, "eef2_gdp_after_translocation", U)
terminal = cell.stock(cytosol, "post_translocation_peptidyl_ile_80s", U)
reaction = IleDelivery(occupied=occupied, ternary=bound, waiting=waiting, translocating=ready,
                       empty=free, spent=inactive, phosphate=phosphate_c, accommodated=accommodated,
                       donor=gtp, released=gdp, inactive_factor=spent_factor, terminal=terminal,
                       factor=e.active, moving=moving, recycled=tr.free, product=q.product)
parts: tuple[Component, ...] = (reaction,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (waiting, occupied, accommodated, ready, moving, spent_factor, terminal)}
