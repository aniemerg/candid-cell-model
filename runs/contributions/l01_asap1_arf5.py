"""Additional ASAP1 occupancy on surface PI(4,5)P2.

Q9ULH1, PMID 9819391 supports phosphoinositide-dependent Arf GAP
activity. Use ARF5 specificity from UniProt. The cadherin screen
alone does not specify direct binding. Assume mobile ASAP1 dimers
can redistribute from the available sorting pool. Treat IQSEC1's
existing effective reset as background excluding this added pulse.
Preserve its buffered nucleotide exchange and phosphate convention.

At fixed IQSEC1 and ARF5 vary available ASAP1. Compare beta1-tail
uptake and PLC substrate availability. Keep GDP plus GTP ARF5 fixed.
Each bound dimer retains one effective lipid and leaves the mobile
sorting pool until release. Reuse free dimer turnover in l01_arf4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_asap1_fip3 import asap
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l11_iqsec1 import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Arf5GAP(Component):
    source = (
        "Assume one effective surface contact per dimer, unit capture "
        "at unit inputs and 2 T residence as for ezrin. Match background "
        "reset at one U recruited dimer, sharing two ARF5 uses per T."
    )
    dimer: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=limit * active, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * dimer * lipid,
                    per_cycle=[move(1, dimer, bound), spend(1, lipid)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, dimer), form(1, lipid)])
    reset = flow(source=active, target=inactive, rate=hydrolysis * bound * active, publish_total=True)


bound = cell.stock(cytosol, "surface_asap1_dimer_pip2", U)
parts: tuple[Component, ...] = (
    Arf5GAP(dimer=asap, lipid=pip2, bound=bound, active=gtp, inactive=gdp),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
