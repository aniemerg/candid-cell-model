"""R-HSA-9624798, LBR binds KPNB1. This cell has inner-membrane LBR
(l06_lbr) with its sterol reductase activity, its CDK1 mark
(l10_lbr_s71) and its MeCP2 pairing (l04_mecp2_lbr), and it has
importin beta as the carrier of several import routes, but the two
never met. At nuclear envelope reformation importin beta holds the
nucleoplasmic domain of LBR and RanGTP takes it off again, which is the
step added here.

The free partner that becomes limiting is importin beta, the shared
ER-accessible pool of l06_parp16 that the KPNA1 cargo route, the
ribosomal protein routes (l06_rpl18a, l06_rpl23a), histone H1
(l04_h10_import), SNUPN and EMG1 all draw on, so holding LBR takes
carrier away from import. Free LBR is depleted in the same step, so the
reactions that see that are its sterol reduction, its CDK1 mark and the
MeCP2 pairing. Release spends one nuclear RanGTP and leaves the
KPNB1:RanGTP of l08_kpna1, joining the pool that route already fills,
so the gradient pays for letting go.

Each held unit is one LBR and one importin beta, counted in both. The
ADP-ribosylated carrier of l06_parp16 is not distinguished here.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_xpot import ran_gtp
from runs.contributions.l06_lbr import active
from runs.contributions.l06_parp16 import target as beta
from runs.contributions.l08_kpna1 import complexed
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CarrierHold(Component):
    source = (
        "R-HSA-9624798 and PMID 20576617, its reference: importin beta "
        "binds the LBR nucleoplasmic domain and RanGTP releases it, as "
        "recalled and not re-read here, with no affinity or rate taken "
        "from it. Borrowed: the 1/(U T) scaffold capture this cell "
        "uses for nuclear contacts, and the 1/(U T) RanGTP release of "
        "the KPNA1 import route in l08_kpna1. Assumed: one carrier per "
        "LBR, release only by RanGTP so the complex does not simply "
        "fall apart, the held LBR is inactive as a reductase, and "
        "rapid access of the ER-accessible carrier pool to the inner "
        "membrane, which the sterol pools of l06_lbr already assume "
        "for the continuous membrane. Whether this holding targets LBR "
        "or only sequesters it is not resolved; only the amounts "
        "change here."
    )
    receptor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    hold = cycle(rate=capture * receptor * carrier,
                 per_cycle=[move(1, receptor, held), spend(1, carrier)])
    let_go = cycle(rate=release * held * ran,
                   per_cycle=[move(1, held, receptor), move(1, ran, loaded)],
                   publish_extent=True)


# Owned here: the LBR:importin beta complex, spent by the release step
# alone. Free LBR keeps l06_lbr with inner_membrane_lbr_access, the
# carrier keeps l06_parp16 with the share in l08_kpna1, nuclear RanGTP
# keeps l05_xpot and the KPNB1:RanGTP product keeps l08_kpna1.
held = cell.stock(nucleus, "inner_membrane_lbr_kpnb1", U)
parts: tuple[Component, ...] = (
    CarrierHold(receptor=active, carrier=beta, held=held, ran=ran_gtp,
                loaded=complexed).named("l06_lbr_kpnb1_hold"),
    Access(pool=held).named("l06_lbr_kpnb1_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
