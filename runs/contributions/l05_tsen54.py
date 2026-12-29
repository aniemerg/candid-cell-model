"""CPX-2707 PMID 34584079. Count one TSEN2:54 and one TSEN15:34
dimer per tetramer. Assume stable assembly on the observation scale.
Use preformed dimer pulses in place of equivalent initial l05_tsen
active enzyme. Its sustained supply remains the sole replenishment.
Both tetramer and CLP1-bound complex cleave (same coefficient), while
CLP1 in the latter is unavailable for PCF11 or free exon capture.
Do not impose obligatory exon phosphorylation during cleavage.
Assume 1/T at unit inputs, 2 T CLP1 residence, and 2/T shared
access. Count bound complex in TSEN and CLP1 totals. Compare RTCB
ligation with cleavage-factor II assembly at fixed total CLP1."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell, nucleus
from cellmodel import proportional, share
from runs.contributions import l05_tsen as t, l06_clp1 as kinase


class SplicingComplex(Component):
    source = __doc__
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    clp1: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    pairs: Stock = reads_amount(U)
    intron: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(core, capacity=ceiling * core, grant=proportional)
    substrates = share(tyr, capacity=ceiling * tyr, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=association * first * second,
                     per_cycle=[spend(1, first), spend(1, second), form(1, core)])
    recruit = cycle(rate=association * core * clp1,
                    per_cycle=[spend(1, core), spend(1, clp1), form(1, complete)])
    detach = cycle(rate=release * complete,
                   per_cycle=[spend(1, complete), form(1, core), form(1, clp1)])
    excise = cycle(rate=t.reaction.cleavage * complete * tyr,
                   per_cycle=[spend(1, tyr), form(1, pairs), form(1, intron)], publish_extent=True)


first = cell.stock(nucleus, "tsen2_tsen54", U)
second = cell.stock(nucleus, "tsen15_tsen34", U)
complete = cell.stock(nucleus, "tsen_clp1", U)
reaction = SplicingComplex(
    first=first,
    second=second,
    complete=complete,
    core=t.active,
    clp1=kinase.active,
    tyr=t.tyr,
    pairs=t.pairs,
    intron=t.intron,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    first: 0 * U,
    second: 0 * U,
    complete: 0 * U,
}
