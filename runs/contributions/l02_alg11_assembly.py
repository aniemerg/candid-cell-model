"""Q2TAA5. Can an ALG1 assembly limit simultaneous M3 and M4 processing?

PMID 15044395 reports distinct yeast complexes containing multiple
Alg1 copies and either Alg2 or Alg11. Borrow the Alg11 branch as
a human sensitivity case with the minimal two ALG1, one ALG11
composition. Retain basal activity of unassembled proteins. Preserve
two ALG1 sites after association, but require competition for the
one assembled ALG11 site. The separate ALG2 branch stays unresolved.
All reactions occur on the cytosolic ER face.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_alg11 import active, m3, m4, m5, mannose, gdp
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_alg1 import alg1, ready, m1, MannoseTransfer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlgOnePair(Component):
    source = "Assume unit dimerization and 2 T dimer lifetime before dissociation."
    free: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=bind * free * free, per_cycle=[spend(2, free), form(1, paired)])
    release = cycle(rate=off * paired, per_cycle=[spend(1, paired), form(2, free)])


class AlgElevenDock(ProteoglycanRetention):
    source = "Assume a single ALG11 docking site and match dimer association and release."


class BoundMannosylation(Component):
    source = (
        "Assume acceptor association 1/(U T) with 1 T escape. "
        "At 1 U donor let transfer match escape. One GDP per addition "
        "with release of the extended lipid and intact trimer."
    )
    complexed: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * complexed * acceptor,
                 per_cycle=[move(1, complexed, held), spend(1, acceptor)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, complexed), form(1, acceptor)])
    transfer = cycle(rate=activity * held * donor, per_cycle=[
        move(1, held, complexed), form(1, extended), move(1, donor, released),
    ], publish_extent=True)


pair, triple, three, four = states = tuple(cell.stock(cytosol, "er_" + name, U) for name in (
    "alg1_dimer", "alg1_dimer_alg11", "alg1_dimer_alg11_m3", "alg1_dimer_alg11_m4",
))
parts: tuple[Component, ...] = (
    *(Access(pool=pool).named("alg_assembly_" + label) for pool, label in (
        (alg1, "one"), (active, "eleven"), (pair, "pair"), (triple, "triple"),
        (three, "held3"), (four, "held4"), (m3, "m3"), (m4, "m4"), (ready, "chitobiose"),
    )),
    AlgOnePair(free=alg1, paired=pair),
    AlgElevenDock(core=pair, partner=active, bound=triple, off=0.5 / T),
    *(MannoseTransfer(enzyme=pool, acceptor=ready, product=m1, donor=mannose,
                      released=gdp, activity=2 / (U * U * T)).named(f"paired_alg1_{n}")
      for n, pool in enumerate(states)),
    *(BoundMannosylation(complexed=triple, acceptor=before, held=held, extended=after,
                         donor=mannose, released=gdp).named(f"paired_alg11_{n}")
      for n, before, held, after in ((4, m3, three, m4), (5, m4, four, m5))),
)
# Compare M5 delivery with dimerization on or off. Count two ALG1
# per state and one ALG11 per trimer. Include one carrier and three
# or four mannoses per occupied trimer in the lipid balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
