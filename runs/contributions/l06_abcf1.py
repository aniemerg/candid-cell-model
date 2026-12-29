"""Compare ABCF1-2 pulses while following MARS1 carrier availability.
For an isolated cohort disable the implicit eIF2 start in l05_bhmt2.
Count ternary complex toward eIF2 and tRNA totals. Commitment returns
one carrier, spends one bound GTP and incorporates one methionine.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l05_bhmt2 as charging, l05_exchange as fx
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AssistedLoading(Component):
    source = (
        "Q8NE71-2 PMID 19570978 supports initiation. PMID 10931828 "
        "supports enhanced Met-tRNA association with mammalian eIF2. "
        "Model an assisted channel alongside implicit basal recruitment. "
        "ATP-bound competence implicit, ATP cost unknown. Assume assisted "
        "loading, reversible release and pooled MAP1B commitment each take "
        "1 T at unit stocks. Allow two unit requests/T for charged carrier."
    )
    helper: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(charged, capacity=limit * charged, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    commitment = parameter(1 / (U * U * T), nonnegative=True)
    assist = cycle(rate=capture * helper * ready * charged,
                   per_cycle=[move(1, ready, complex_), spend(1, charged)])
    detach = cycle(rate=release * complex_,
                   per_cycle=[move(1, complex_, ready), form(1, charged)])
    start_chain = cycle(rate=commitment * complex_ * licensed * free,
                        per_cycle=[move(1, free, engaged), move(1, complex_, spent),
                                   form(1, carrier), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_abcf1_isoform2", U)
loaded = cell.stock(cytosol, "eif2_gtp_met_trna_t6a", U)
route = AssistedLoading(helper=active, ready=fx.ready, charged=charging.charged,
                        complex_=loaded, licensed=charging.cap.licensed, free=charging.tr.free,
                        engaged=charging.cap.engaged, carrier=charging.modified, spent=fx.spent,
                        pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional cytosolic isoform pulse.")
loss = degradation(active, 0.1 / T, source="Borrow MARS1 10 T lifetime, no T to hours mapping.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, loaded: 0 * U}
