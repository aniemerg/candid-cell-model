"""CORUM-7123. GRPEL1 and GRPEL2 pair, which steadies both exchange factors.

PMID 28848044 (Srivastava 2017, human cells, abstract read): GRPEL1
and GRPEL2 associate with mitochondrial HSP70 (HSPA9) as a
hetero-oligomeric subcomplex. Forming it is critical for the stability
of the two factors and regulates HSPA9 functions, preprotein import
among them.

l03_grpel1 and l03_grpel2 keep separate dimers that each lose protein
at their own rate, and only GRPEL1 exchanges ADP. Here one free dimer
of each joins into a subcomplex that is not turned over while it lasts
and that exchanges ADP on the HSPA9 left holding an imported client,
through the GRPEL1 step of l03_grpel1. The stoichiometry of the
subcomplex is not given in the abstract; one dimer of each is assumed.

Another component sees GRPEL2 change from a pure competitor for the
motor into a partner. With GRPEL2 supplied, less GRPEL1 is lost and
free HSPA9 returns to ALDH18A1, TFAM and other PAM clients by a second
route, while GRPEL2 outside the pair still pauses the motor. GRPEL2
starts at zero in l03_grpel2 and has no row in the hepatocyte tables
(unknown, not zero), so the default cell is unchanged. GRPEL1 and
GRPEL2 are each counted free, paired, and once per occupied motor.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_grpel1 import MotorExchange, factor as first
from runs.contributions.l03_grpel2 import factor as second
from runs.contributions.l03_p5cs import active, adp_m, bound, motor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ExchangeFactorPairing(Component):
    source = (
        "PMID 28848044, qualitative. Assumed 1/(U T) association and a "
        "10 T mean stay. No affinity or lifetime was taken from it. "
        "Protection from loss is assumed complete while paired."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    parting = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=binding * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, pair)], publish_extent=True)
    part = cycle(rate=parting * pair,
                 per_cycle=[spend(1, pair), form(1, first), form(1, second)])


class PairedExchange(MotorExchange):
    source = (
        "PMID 28848044 finds the subcomplex on HSPA9 and import "
        "regulated by it. Borrow the unit encounter and 1 T release of "
        "GRPEL1 in l03_grpel1 for the pair. No difference in exchange "
        "rate between pair and GRPEL1 alone was read or assumed."
    )


pair = cell.stock(matrix, "grpel1_grpel2_subcomplex", U)
occupied = cell.stock(matrix, "grpel1_grpel2_hspa9_adp_aldh18a1", U)
parts: tuple[Component, ...] = (
    ExchangeFactorPairing(first=first, second=second, pair=pair).named("l03_grpel1_grpel2_pairing"),
    PairedExchange(factor=pair, loaded=bound, occupied=occupied, free=motor,
                   client=active, nucleotide=adp_m).named("l03_grpel_pair_motor_exchange"),
    Access(pool=pair).named("l03_grpel_pair_access"),
)
# Free GRPEL1, free GRPEL2 and the ADP-bound motor keep their policies in
# l03_grpel1 and l03_grpel2. Illustrative: supply GRPEL2 and compare free
# GRPEL1, free HSPA9 and P5CS delivery.
start: dict[Stock, Quantity] = {pair: 0 * U, occupied: 0 * U}
