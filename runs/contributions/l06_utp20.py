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


class UTP20Recruitment(Component):
    source = (
        "O75691 rows 72709 (IMP, PMID 17498821 human DRIM and 18S "
        "processing) and 72727 (IDA, PMID 34516797 human SSU processome "
        "cryo-EM). Model a structural participant. Assume other factors "
        "can first bind precursor and that one UTP20 completes a set "
        "retained thereafter through recycling. The shared processome "
        "performs cleavage. Borrow its folding coefficient and assume "
        "1/T fractional completion at 0.25 U UTP20. The 2/T precursor "
        "access limit shares excess demand with intact sets."
    )
    precursor: Stock = reads_amount(U)
    incomplete: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    utp20: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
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
        per_cycle=[spend(1, utp20), spend(1, waiting), form(1, pre)],
        publish_extent=True,
    )


incomplete = cell.stock(nucleus, "ssu_sets_lacking_utp20", U)
waiting = cell.stock(nucleus, "precursor_waiting_for_utp20", U)
utp20 = cell.stock(nucleus, "unbound_utp20", U)
assembly = UTP20Recruitment(
    precursor=l07_sl1.pre_rrna, incomplete=incomplete, waiting=waiting, utp20=utp20, pre=ss.pre,
)
parts: tuple[Component, ...] = (assembly,)
# Closed pulse like the existing sets. Reference sets already contain UTP20.
start: dict[Stock, Quantity] = {incomplete: 0 * U, waiting: 0 * U, utp20: 0 * U}
