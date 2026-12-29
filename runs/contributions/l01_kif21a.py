"""KANK1-localized KIF21A pauses addition to a TUBA1B end cohort.

Q7Z4S6 PMID 24120883 supports cortical recruitment by KANK1 and
microtubule growth inhibition. Treat captured KANK1 sites as a rapid
localization signal in the dilute motor limit. They remain available
for vesicle guidance. Resolve an optional preactivated motor cohort
with one occupied terminal dimer per paused motor. Restrict to a
short cortical pulse without catastrophe or end nucleotide change.

At fixed motor vary KANK1 sites and compare terminal burial and
IFT74 substrate. Count paused once in terminal ends, once in motor
and once as a GTP dimer. Reopen without adding a dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_kank1 import tethered
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_tuba1b import tip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalPause(Component):
    source = (
        "Assume one effective terminal motor step per pause at unit "
        "partners in 1 T. Earlier transport unresolved. One ATP per "
        "step, water buffered. Borrow 2 T KANK1 residence and assume "
        "1 U half-localization. TUBA1C supplies terminal access."
    )
    motor: Stock = reads_amount(U)
    cortex: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(motor, capacity=limit * motor, grant=proportional)
    step = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pause = cycle(rate=step * motor * end * atp * cortex / (1 * U + cortex),
                  per_cycle=[move(1, end, paused), spend(1, motor), move(1, atp, adp), form(1, pi)],
                  publish_extent=True)
    resume = cycle(rate=release * paused, per_cycle=[move(1, paused, end), form(1, motor)])


motor = cell.stock(cytosol, "mobile_active_kif21a", U)
paused = cell.stock(cytosol, "tuba1b_kif21a_paused", U)
parts: tuple[Component, ...] = (
    CorticalPause(motor=motor, cortex=tethered, end=tip, paused=paused,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(motor, 0 * U / T, source="Optional activated KIF21A motor pulse."),
    degradation(motor, 0.05 / T, source="Borrow mobile KIF2A 20 T lifetime."),
)
start: dict[Stock, Quantity] = {motor: 0 * U, paused: 0 * U}
