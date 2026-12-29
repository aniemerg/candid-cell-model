"""A conditional nascent PCF11 pulse with a premature termination choice.

Human PCF11 autoregulation by intronic PAS1 (PMC6458999 Fig 5).
R-HSA-9970282 supports general U1 suppression of intronic cleavage.
Assume protection applies at this site when occupied by U1. Treat
a PCF11:CLP1 dimer as the effective PCF11 input to premature CPA.
Count a CPSF3-containing core acting catalytically with CF II. One
premature upstream and one downstream piece per cut. R-HSA-9970429
motivates release after tailing. Count one core, RBBP6 and CF II in
premature, primed and tailed. Assume short-lived accessory contacts
before priming, rapid ubiquitin reset and permissive PP1 and A complex.

Both unoccupied and protected transcripts can progress past PAS1.
Pool completion, processing and export in that delay. New PCF11
enters the nuclear pool after translation with rapid import. Only free
protein retires. Each protected transcript reserves one U1. A shift
toward early cleavage reduces PCF11 supply for CF II and FOS processing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l04_u1 as early, l04_core_cpa as cpa, l04_cfiim as cf, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.contributions import l04_cpsf6 as processing, l04_paxt as paxt, l04_fos_cpsf3 as fos
from runs.contributions import l05_dtd1 as products, l10_exchange as energy
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class IntronicChoice(Component):
    source = (
        "Borrow U1 capture and release from ACTB and 1 T completion "
        "from RNA export. Assume 1 T premature cleavage at unit core "
        "and 0.1 U CF II as for FOS. No site-specific occupancy inferred."
    )
    nascent: Stock = reads_amount(U)
    u1: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    premature: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    rbbp6: Stock = reads_amount(U)
    binder: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    tailed: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    # R-HSA-9970191. Rapid CLP1 ATP occupancy as at the proximal
    # site. Assume unit RBBP6 and ATP for the reference hazard.
    cleavage = parameter(20 / (U * U * U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=early.actb.capture * nascent * u1,
                    per_cycle=[move(1, nascent, protected), spend(1, u1)])
    detach = cycle(rate=early.actb.exchange * protected,
                   per_cycle=[move(1, protected, nascent), form(1, u1)])
    truncate = cycle(
        rate=cleavage * nascent * core * dimer * rbbp6 * atp / (atp + 1 * U),
        per_cycle=[move(1, nascent, premature), form(1, downstream),
                   spend(1, core), spend(1, dimer), spend(1, rbbp6)], publish_extent=True,
    )
    # As for FOS, assume 1 T per step at unit partners. Account
    # for PAPOLA residence from primer synthesis onward.
    initiation = parameter(1 / (U * U * T), nonnegative=True)
    extension = parameter(1 / (U * U * T), nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    prime = cycle(rate=initiation * pap * premature * atp,
                  per_cycle=[move(1, premature, primed), spend(1, pap),
                             spend(10, atp), form(10, ppi)])
    extend = cycle(rate=extension * binder * primed * atp,
                   per_cycle=[move(1, primed, tailed), spend(1, binder), spend(240, atp), form(240, ppi)])
    release = cycle(rate=recycling * tailed,
                    per_cycle=[move(1, tailed, released), form(1, core), form(1, dimer),
                               form(1, pap), form(1, rbbp6), form(1, binder)], publish_extent=True)
    bypass = flow(source=nascent, target=message, rate=completion * nascent)
    complete = cycle(rate=completion * protected,
                     per_cycle=[move(1, protected, message), form(1, u1)])


nascent = cell.stock(nucleus, "pcf11_pas1_pre_mrna", U)
protected = cell.stock(nucleus, "u1_pcf11_pas1", U)
premature = cell.stock(nucleus, "pcf11_pas1_cut", U)
primed = cell.stock(nucleus, "pcf11_pas1_a10", U)
tailed = cell.stock(nucleus, "pcf11_pas1_a250_cpa", U)
released = cell.stock(nucleus, "pcf11_pas1_polyadenylated", U)
downstream = cell.stock(nucleus, "pcf11_pas1_fragment", U)
message = cell.stock(cytosol, "full_length_pcf11_mrna", U)
inactive = cell.stock(cytosol, "inactive_pcf11_mrna", U)
engaged = cell.stock(cytosol, "pcf11_ribosomes", U)
parts: tuple[Component, ...] = (
    IntronicChoice(nascent=nascent, u1=early.free_u1, protected=protected, core=cpa.core,
                   pap=processing.papola, rbbp6=fos.rbbp6, binder=paxt.pabpn1,
                   primed=primed, tailed=tailed, released=released, atp=energy.atp_c, ppi=products.ppi,
                   dimer=cf.dimer, premature=premature, downstream=downstream, message=message),
    early.U1Access(free=nascent).named("pcf11_pas_access"),
    early.U1Access(free=protected).named("pcf11_u1_access"),
    Access(pool=fos.rbbp6).named("rbbp6_access"),
    Access(pool=cf.pcf11).named("free_pcf11_access"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=cf.pcf11).named("pcf11_translation"),
    tr.MessageDecay(message=message, inactive=inactive).named("pcf11_decay"),
    degradation(cf.pcf11, 0.1 / T, source="Borrow free CLP1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (nascent, protected, premature, primed, tailed, released, downstream, message, inactive, engaged)
}
