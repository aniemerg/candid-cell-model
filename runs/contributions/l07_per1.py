"""R-HSA-9909561. Resolve PER1 mRNA before joining the PER1/2 protein pool.

PMID 10857746, additive E-boxes. Treat five sites with equal independent
occupancy as one normalized average. Assume interchangeable CLOCK and
NPAS2 as inferred from mouse. Reuse PER1's third including D-box activity
and deduct the NAMPT share once. Neither alternative generates PER2.

Kojima et al. 2007, mouse LARK inference in Reactome. Assume rapidly
shuttling RBM4 can bind the PER1 untranslated region. One factor held
per message competes with MAPT processing. Compare initiation counts
at equal total message. Both forms decay at the same rate, liberating
RBM4 on shortening. Engaged ribosomes can finish after factor departure.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l07_clock as c, l07_dbp_per1 as d, transcription as tx, translation as tr
from runs.contributions.l04_bmal1 import allocation
from runs.contributions.l06_rbm4 import free as rbm4
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_npas2 import pair
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Per1Message(c.ClockOutput):
    source = "Assume DBP half activation at 10% of the DBP promoter scale."
    npas: Stock = reads_amount(U)
    dbp: Stock = reads_amount(U)
    half = parameter(0.0001 * U, within=(0.00000001, 1000))
    transcribe = flow(
        source=external("implicit_nucleotides"), target=c.ClockOutput.message,
        rate=(1 - allocation.fraction) * ac.elongation.turnover * d.per1_weight.of(
            c.per_family.of(c.ClockOutput.productive, c.ClockOutput.actb, c.ClockOutput.aldh2,
                            c.ClockOutput.activator + npas, c.ClockOutput.cry, c.ClockOutput.per),
            c.ClockOutput.productive, c.ClockOutput.actb, c.ClockOutput.aldh2, dbp, half,
        ), publish_total=True,
    )


class LarkBinding(BAF45Binding):
    source = "Borrow 1/(U T) MAPT encounter and assume 2 T residence."
    inactive: Stock = reads_amount(U)
    shortening = parameter(0.25 / T, nonnegative=True)
    retire = cycle(rate=shortening * BAF45Binding.assembled,
                   per_cycle=[spend(1, BAF45Binding.assembled), form(1, inactive), form(1, BAF45Binding.partner)])


class Per1Loading(tr.Translation):
    source = "Assume twofold loading of RBM4-bound PER1, borrowing the MAPT effect scale."
    bound: Stock = reads_amount(U)
    enhance = parameter(2, nonnegative=True)
    initiate = flow(source=tr.Translation.free, target=tr.Translation.engaged,
                    rate=tr.Translation.loading * (tr.Translation.message + enhance * bound)
                    * tr.Translation.free, publish_total=True)


message, inactive, engaged, bound = (cell.stock(cytosol, name, U) for name in (
    "per1_mrna", "inactive_per1_mrna", "per1_ribosomes", "per1_rbm4",
))
parts: tuple[Component, ...] = (
    Per1Message(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                activator=c.clock_bmal1, npas=pair, dbp=d.dbp, cry=c.cry, per=c.per, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("per1_decay"),
    LarkBinding(scaffold=message, partner=rbm4, assembled=bound, inactive=inactive),
    RemodelerAccess(pool=message).named("per1_message_access"),
    RemodelerAccess(pool=bound).named("per1_rbm4_access"),
    Per1Loading(message=message, bound=bound, free=tr.free, engaged=engaged, product=c.per),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, bound)}
