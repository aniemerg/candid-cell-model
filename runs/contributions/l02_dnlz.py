"""Q5SXM8. Can escort occupancy limit the supply of matrix motors?

PMIDs 23462535 and 21530495 support human zinc-loaded Hep1
protection against mortalin aggregation and ATPase stimulation.
Follow a separate newly arrived nucleotide-free HSPA9 pulse in
place of equal direct motor input. Count the first pairwise loss
of soluble chains as an unresolved aggregate nucleus. Assume escape
to a competent form by either spontaneous maturation or an escorted
ATPase cycle. No aggregate reversal or obligatory ATP cost inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l03_p5cs import motor, atp_m, adp_m, phosphate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MortalinEscort(Component):
    source = (
        "One zinc-loaded escort equivalent per chain. Assume 1 T binding "
        "and hydrolysis at unit inputs. Set spontaneous hazard to 0.2/T "
        "and aggregation to the same initial per-chain hazard at 1 U."
    )
    escort: Stock = reads_amount(U)
    new: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    service = parameter(1 / (U * T), nonnegative=True)
    collision = parameter(0.1 / (U * T), nonnegative=True)
    escape = parameter(0.2 / T, nonnegative=True)
    aggregate = cycle(rate=collision * new * new, per_cycle=[spend(2, new), form(1, paired)])
    bypass = flow(source=new, target=ready, rate=escape * new)
    stabilize = cycle(rate=capture * new * escort, per_cycle=[move(1, new, held), spend(1, escort)])
    deliver = cycle(rate=service * held * atp, per_cycle=[
        move(1, held, ready), form(1, escort), move(1, atp, adp), form(1, pi),
    ], publish_extent=True)


escort, new, held, paired = states = tuple(cell.stock(matrix, name, U) for name in (
    "zn_loaded_dnlz", "new_apo_hspa9", "dnlz_hspa9", "hspa9_aggregate_pairs",
))
parts: tuple[Component, ...] = (
    Access(pool=escort).named("dnlz_access"),
    Access(pool=new).named("new_mortalin_access"),
    MortalinEscort(escort=escort, new=new, held=held, paired=paired, ready=motor,
                    atp=atp_m, adp=adp_m, pi=phosphate),
    synthesis(escort, 0 * U / T, source="Conditional delivery of mature DNLZ."),
    degradation(escort, 0.05 / T, source="Borrow free motor 20 T lifetime."),
)
# Compare P5CS import across DNLZ amounts. Add new + held + 2*paired
# to HSPA9 totals and held to DNLZ. Each delivery adds one Pi and ADP.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
