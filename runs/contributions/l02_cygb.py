"""One-electron cytoglobin recycling feeds back into NDOR1 allocation.

Q8WWM9 rows 577054–55 (IDA). PMID 28671819 shows human cytoglobin
reduction with cytochrome b5 in vitro. Test the existing soluble b5
assay pool as an electron donor, keeping ER b5 separate. Its regeneration
by l06_ndor1 is a coupling hypothesis. The study used the NADH reductase
system, so no physiological preference for NDOR1 is implied.

R-HSA-5340214, added by slot 08. Oxygen binding is now a step of
its own. PMID 14530264 (Hamdane 2003, human protein): cytoglobin
binds oxygen reversibly in competition with its distal histidine.
PMID 15299006 (Fago 2004, recombinant human protein): binding is
cooperative, pH independent, and tighter than in neuroglobin.
Reduced ferric heme returns as deoxy ferrous heme, which takes one
oxygen from the shared cytosolic pool of l02_csad and can give it
back. Nitric oxide dioxygenation uses the bound oxygen, so each
nitrate now costs one oxygen. Free oxygen limits reloading, and
the many oxygenases on that pool see what cytoglobin holds or
uses. With oxygen exhausted the cycle stops at deoxy heme.
Cooperativity and the redox-linked affinity change are not coded.
The oxygen step is implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_csad import oxygen
from runs.contributions.l06_ndor1 import b5, b5_reduced
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CytoglobinCycle(Component):
    source = (
        "Q8WWM9 GO:0141118. One nitrate per nitric oxide and one "
        "b5 electron per ferric center restored. Neglect synthesis, "
        "heme loss and degradation within the 4 T tracer interval. "
        "Test a 1 T redox scale at unit concentrations and a twofold "
        "faster oxygenated reaction to expose potential donor limitation. "
        "Oxygen binding: PMID 14530264 and 15299006 for reversible "
        "binding tighter than neuroglobin. Assume the l03_ngb "
        "1/(U T) loading and half its release, 0.5/T. The direction "
        "of the difference is measured, its size is assumed. One "
        "oxygen per heme. Histidine competition is folded into the "
        "effective loading rate."
    )
    oxygenated: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(2 / (U * T), nonnegative=True)
    reduction = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    unloading = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=loading * ferrous * gas,
                 per_cycle=[move(1, ferrous, oxygenated), spend(1, gas)], publish_extent=True)
    unbind = cycle(rate=unloading * oxygenated,
                   per_cycle=[move(1, oxygenated, ferrous), form(1, gas)])
    oxygenate = cycle(
        rate=turnover * oxygenated * substrate,
        per_cycle=[move(1, oxygenated, ferric), move(1, substrate, product)],
        publish_extent=True,
    )
    recover = cycle(
        rate=reduction * ferric * donor,
        per_cycle=[move(1, ferric, ferrous), move(1, donor, acceptor)],
        publish_extent=True,
    )


oxygenated = cell.stock(cytosol, "oxygenated_cygb", U)
ferric = cell.stock(cytosol, "ferric_cygb", U)
deoxy = cell.stock(cytosol, "deoxy_cygb", U)
nitric_oxide = cell.stock(cytosol, "nitric_oxide", U)
nitrate = cell.stock(cytosol, "nitrate", U)
route = CytoglobinCycle(oxygenated=oxygenated, ferrous=deoxy, gas=oxygen, ferric=ferric,
                        donor=b5_reduced, acceptor=b5, substrate=nitric_oxide, product=nitrate)
parts: tuple[Component, ...] = (route,)
# Pulse nitric oxide with matched b5 and NADPH. Vary CYGB recycling
# and track NDOR1 heme extent. Both heme pools are individually conserved.
# The synthetic 0.25 U oxygenated pulse can react once without reduction.
# It can also release its oxygen, which adds up to 0.25 U to the shared pool.
start: dict[Stock, Quantity] = {
    oxygenated: 0.25 * U, ferric: 0 * U, deoxy: 0 * U, nitric_oxide: 0 * U, nitrate: 0 * U,
}
