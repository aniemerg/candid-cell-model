"""A cohort of incomplete nucleolar processing sets can wait for UTP20.

Move 0.25 U from l05_processome.available to incomplete and compare with
or without an equal UTP20 pulse. Follow l05_processome.processing.cut and
the release of pre-40S and remaining large-subunit regions. Only the
shared release rule links those two outputs. Human UTP20 evidence is
strongest for 18S processing. We make no independent claim about 28S.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_processome as ss, l07_sl1
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class UTP20Recruitment(Component):
    source = (
        "O75691 rows 72709 (IMP, PMID 17498821 human DRIM and 18S "
        "processing) and 72727 (IDA, PMID 34516797 human SSU processome "
        "cryo-EM). Model a structural participant. Assume other factors "
        "can first bind precursor and that one UTP20 joins a set "
        "retained thereafter through recycling. The shared processome "
        "performs cleavage. Borrow its folding coefficient and assume "
        "1/T fractional completion at 0.25 U UTP20. The 2/T precursor "
        "access limit shares excess demand with intact sets."
    )
    precursor: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    utp20: Stock = reads_amount(U)
    # P25398, PMID 34516797 human processome and PMID 23636399
    # mature ribosome. Resolve eS12 only in this assembly cohort.
    # Assume UTP20 recruitment precedes eS12 capture. Only UTP20
    # follows the recycled factors. One eS12 stays with each 40S.
    partial: Stock = reads_amount(U)
    es12: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    subunits = share(es12, capacity=ceiling * es12, grant=proportional)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    association = parameter(2 / (U * T), nonnegative=True)
    recruitment = parameter(4 / (U * T), nonnegative=True)
    capture = cycle(
        rate=association * precursor * incomplete,
        per_cycle=[spend(1, precursor), spend(1, incomplete), form(1, waiting)],
        publish_extent=True,
    )
    complete = cycle(
        rate=recruitment * utp20 * waiting,
        per_cycle=[spend(1, utp20), spend(1, waiting), form(1, partial)],
        publish_extent=True,
    )


    # Borrow UTP20 encounter coefficient for structural incorporation.
    incorporate = cycle(
        rate=recruitment * es12 * partial,
        per_cycle=[spend(1, es12), spend(1, partial), form(1, pre)],
        publish_extent=True,
    )


partial = cell.stock(nucleus, "utp20_precursor_waiting_for_rps12", U)
es12 = cell.stock(nucleus, "unbound_rps12", U)
incomplete = cell.stock(nucleus, "ssu_sets_lacking_utp20", U)
waiting = cell.stock(nucleus, "precursor_waiting_for_utp20", U)
utp20 = cell.stock(nucleus, "unbound_utp20", U)
assembly = UTP20Recruitment(
    partial=partial, es12=es12,
    precursor=l07_sl1.pre_rrna, incomplete=incomplete, waiting=waiting, utp20=utp20, pre=ss.pre,
)
parts: tuple[Component, ...] = (
    assembly,
    synthesis(es12, 0.0125 * U / T, source="Assume balanced delivery for one 0.25 U cohort."),
    degradation(es12, 0.05 / T, source="Borrow free RPS20 loss. No hepatocyte hour mapping."),
)
# Closed UTP20 pulse like the existing sets. Reference sets already contain UTP20.
start: dict[Stock, Quantity] = {partial: 0 * U, es12: 0.25 * U, incomplete: 0 * U, waiting: 0 * U, utp20: 0 * U}
