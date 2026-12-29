"""EMILIN1 capture on talin-engaged alpha4-beta1.

Q9Y6C2 PMID 18463100 supports recognition of trimeric gC1q by
alpha4-beta1. Interpret the optional l12_krit1 tail pulse as alpha4-
associated throughout. Use without other alpha-specific ligand
cohorts. Supply already assembled extracellular sites following
the l12_laminin111 interface convention. No direct LOX reaction.

Compare free tail return to ICAP1 at matched talin and filament.
Count each complex as one beta1, one talin and one EMILIN1 binding
site. An isolated trimer represents three EMILIN1 chains. Total
hepatocyte copies do not identify extracellular contact density.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_krit1 import attached
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EmilinContact(Component):
    source = (
        "Assume one accessible site per trimer. Borrow laminin-111 "
        "1 T unit-input capture and 2 T residence. Require contact "
        "release before talin turnover. Reuse laminin tail allocation."
    )
    receptor: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * receptor * trimer,
                 per_cycle=[move(1, receptor, bound), spend(1, trimer)], publish_extent=True)
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, receptor), form(1, trimer)])


trimer = cell.stock(cytosol, "matrix_emilin1_trimers", U)
bound = cell.stock(cytosol, "emilin1_alpha4_beta1_talin", U)
parts: tuple[Component, ...] = (EmilinContact(receptor=attached, trimer=trimer, bound=bound),)
start: dict[Stock, Quantity] = {trimer: 0 * U, bound: 0 * U}
