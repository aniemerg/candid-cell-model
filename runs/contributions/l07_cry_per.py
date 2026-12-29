"""Partition a PER2 and CRY1 dominated clock pulse into a transport complex.

R-HSA-9909392 and PMC1513548 support PER-mediated CK1epsilon contact
with CRY in mammalian systems. Use one effective CRY1:PER2:CK1epsilon
unit, without inferring the full oligomer or phosphorylation order.
Compete for free kinase with the separate PER2 degron route. Resolve
one representative phosphate per client in the late arm. The order
is illustrative. Neither the PER2 degron nor CRY1 AMPK sites are generated.

Compare 0 and 0.5 U kinase at matched CRY, PER and SIRT1 promoter
pulses. Follow degron loading and acetyl-BMAL1 blockade. One ATP
becomes ADP per transfer. R-HSA-9909565 supports intact marked import.
Assume a further 1 T for nuclear breakup, buffered phosphatase reset,
rapid Pi exchange and kinase and PER recycling. Nuclear CRY enters the
blocked state directly. No obligatory dependence of import on marking.
Count pair and every trimer in each family total, trimers in kinase
total, nuclear cargo and blocked state once in CRY. Other family
members stay unresolved. Delayed return limits cytosolic degron access.
Count one P in marked, two each in dual and imported until reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l07_clock as c, l07_clockac as locus
from runs.contributions.l07_ck1e import kinase
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CargoContact(NucleosomeContact):
    source = "PMC1513548. Assume 1/(U T) encounters and 2 T residence as for PER2 docking."


class CargoDelivery(Component):
    source = (
        "R-HSA-9909369. Borrow CK1epsilon 1/(U T) transfer. Assume 1 T "
        "mean transit for either entry route and 1 T nuclear equilibration. "
        "Transport work buffered. CRY capture borrows l07_clockac scale."
    )
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    per: Stock = reads_amount(U)
    cry: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    early = cycle(rate=entry * plain,
                  per_cycle=[move(1, plain, cargo), form(1, enzyme), form(1, per)],
                  publish_extent=True)
    per_mark = cycle(rate=transfer * marked * atp,
                     per_cycle=[move(1, marked, dual), move(1, atp, adp)], publish_extent=True)
    late = flow(source=dual, target=imported, rate=entry * dual, publish_total=True)
    recycle = cycle(rate=release * imported,
                    per_cycle=[move(1, imported, cargo), form(1, enzyme), form(1, per), form(2, pi)],
                    publish_extent=True)
    mix = flow(source=cargo, target=cry, rate=release * cargo)
    block = cycle(rate=association * cargo * site,
                  per_cycle=[spend(1, cargo), move(1, site, blocked)], publish_extent=True)


pair = cell.stock(cytosol, "transport_cry1_per2", U)
plain = cell.stock(cytosol, "transport_cry1_per2_csnk1e", U)
marked = cell.stock(cytosol, "transport_pcry1_per2_csnk1e", U)
dual = cell.stock(cytosol, "transport_pcry1_pper2_csnk1e", U)
imported = cell.stock(nucleus, "imported_pcry1_pper2_csnk1e", U)
cargo = cell.stock(nucleus, "delivered_cry1", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, plain, marked, dual, imported, cargo)}
parts: tuple[Component, ...] = (
    CargoContact(reader=c.cry, free=c.per, bound=pair).named("cry_per_transport_pair"),
    CargoContact(reader=kinase, free=pair, bound=plain).named("cry_per_transport_kinase"),
    CargoDelivery(plain=plain, marked=marked, atp=atp_c, adp=adp_c,
                  dual=dual, imported=imported, pi=phosphate_c,
                  enzyme=kinase, per=c.per, cry=c.cry, cargo=cargo,
                  site=locus.modified, blocked=locus.blocked),
    *(RemodelerAccess(pool=s).named("clock_transport_" + s.key.replace(".", "_"))
      for s in (pair, plain, cargo)),
)
