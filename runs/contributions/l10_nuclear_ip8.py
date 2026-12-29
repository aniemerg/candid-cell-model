"""R-HSA-1855157. Select IP6K2. Count one inositol in IP6, 1-IP7
and 1,5-IP8. Two ATP become ADP per full passage. Compare XPR1
export and cytosolic 5-IP7 as nuclear partition varies. Restrict to
rapid pore exchange for ATP, ADP, Pi, IP6 and IP8. Resolve the local
1-IP7 intermediate, separate from 5-IP7 and 5-triphosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l06_ppip5k2 import enzyme, ip8, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ip6k2 import active, six, seven
from runs.nuclear_inventory import cell, nucleus


class NuclearPartition(Component):
    source = (
        "Reactome R-HSA-1855157 and PMC4472268 human PPIP5K2 nuclear "
        "localization. Assume minority nuclear residence with 0.05/T "
        "import and 0.5/T return. Only cytosolic forms turn over."
    )
    available: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    entry = parameter(0.05 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=available, target=local, rate=entry * available)
    leave = flow(source=local, target=available, rate=exit_rate * local)


class OneFirst(Component):
    source = (
        "PMIDs 11502751 and 17412958, Reactome nuclear assignment. "
        "Assume minor IP6 phosphorylation by PPIP5K2 at 10% of its "
        "5-IP7 rate, IP6K2 dilute 1/T unit-input transfer and "
        "l06_ppip5k2 phosphate-sensitive hydrolysis extended to "
        "1-IP7 with 1 U inhibition scale. R-HSA-1855207 and PMID "
        "18355727 support 5-IP7 synthesis. Assume rapid exchange "
        "of 5-IP7 with DIPP1 and equal 1 U competition midpoints "
        "for each competing pair. Match the cytosolic IP6K2 and "
        "PPIP5K2 dilute slopes at 1/T with unit ATP and substrate. "
        "Buffer water and protons."
    )
    one: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    alternate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    first = parameter(0.1 / (U * U * T), nonnegative=True)
    second = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    _one = one / (1 + (precursor + alternate) / (1 * U))
    _five = five / (1 + (precursor + intermediate) / (1 * U))
    prime = cycle(rate=first * _one * precursor * atp,
                  per_cycle=[move(1, precursor, intermediate), move(1, atp, adp)])
    erase = cycle(rate=hydrolysis * one * intermediate / (1 + pi / (1 * U)),
                  per_cycle=[move(1, intermediate, precursor), form(1, pi)])
    complete = cycle(rate=second * _five * intermediate * atp,
                     per_cycle=[move(1, intermediate, product), move(1, atp, adp)], publish_extent=True)
    charge_five = cycle(rate=second * _five * precursor * atp,
                        per_cycle=[move(1, precursor, alternate), move(1, atp, adp)], publish_extent=True)
    finish_one = cycle(rate=second * _one * alternate * atp,
                       per_cycle=[move(1, alternate, product), move(1, atp, adp)], publish_extent=True)


one, five, ip7 = (
    cell.stock(nucleus, name, U) for name in ("nuclear_ppip5k2", "nuclear_ip6k2", "one_ip7")
)
parts: tuple[Component, ...] = (
    *(part for free, local, name in ((enzyme, one, "ppip5k2"), (active, five, "ip6k2"))
      for part in (
          Access(pool=free).named(name + "_import_access"),
          NuclearPartition(available=free, local=local).named(name + "_nuclear_exchange"),
      )),
    Access(pool=ip7).named("nuclear_one_ip7_access"),
    OneFirst(one=one, five=five, precursor=six, intermediate=ip7, alternate=seven, product=ip8,
             atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (one, five, ip7)}
