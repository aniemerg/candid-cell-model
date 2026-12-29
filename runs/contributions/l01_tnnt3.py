"""Fast skeletal pulse. Compare MYLK2 activation and SERCA demand
at equal total calcium as TNNT3 varies. Assign shared striated TPM1
to ACTA1 with cardiac inputs absent. Each decorated state holds seven
ADP-actins, one tropomyosin dimer and one TNNC2:TNNI2:TNNT3.
Count one or two calcium respectively in partial and open segments.
Existing fast head ATPase reads residual calcium. Do not duplicate it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_actc1 import tropomyosin
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_tnni3 import TroponinAssembly
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_acta1 import retained
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FastThinGate(Component):
    source = (
        "P45378 PMID 17194691 fast troponin interaction. PMID 9315850 "
        "two regulatory Ca sites in fast skeletal muscle. Assume equal "
        "independent sites with cardiac 1/(U T) capture and 1/T release "
        "per site. Only doubly occupied units open. Structural ions "
        "buffered. Borrow slow unit decoration and cardiac C-I first order."
    )
    polymer: Stock = reads_amount(U)
    tpm: Stock = reads_amount(U)
    tnn: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    decorate = cycle(rate=assembly * (polymer / 7) * tpm * tnn,
                     per_cycle=[spend(7, polymer), spend(1, tpm), move(1, tnn, closed)])
    first = cycle(rate=2 * bind * closed * ca, per_cycle=[move(1, closed, partial), spend(1, ca)])
    second = cycle(rate=bind * partial * ca, per_cycle=[move(1, partial, opened), spend(1, ca)],
                   publish_extent=True)
    lose = cycle(rate=2 * off * opened, per_cycle=[move(1, opened, partial), form(1, ca)])
    clear = cycle(rate=off * partial, per_cycle=[move(1, partial, closed), form(1, ca)])


c, i, t, pair, trimer, closed, partial, opened = states = tuple(cell.stock(cytosol, name, U)
    for name in ("free_tnnc2", "free_tnni2", "free_tnnt3", "tnnc2_tnni2", "fast_skeletal_troponin",
                 "fast_acta1_blocked", "fast_acta1_one_ca", "fast_acta1_permissive"))
parts: tuple[Component, ...] = (
    TroponinAssembly(calcium_sensor=c, inhibitor=i, anchor=t, pair=pair, trimer=trimer).named("fast_tnn"),
    FastThinGate(polymer=retained, tpm=tropomyosin, tnn=trimer, ca=calcium,
                 closed=closed, partial=partial, opened=opened),
    Access(pool=retained).named("retained_acta1_access"),
    Access(pool=partial).named("fast_tnn_partial_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
