"""Unmethylated dyads partition KDM2A between CpG islands and SCF.

Q9Y2K7, PMID 20417597. CXXC-directed recruitment and local H3K36me2
loss motivate a second state of l09_kdm2a.receptor. Use one accessible
dyad per effective docking site. Assume temporary exclusion from
DNMT3A/B while bound. The prior free-enzyme route remains. Resolve
the robust me2 to me1 step only given uncertain me1 turnover
(PMC8120640). Downstream me1 removal remains with long KDM2B.

At matched unmodified CpG and K36me2 pulses compare docking on and off.
Count each occupied dyad in both the DNA and receptor balances. Follow
SCF assembly, DNMT3A recruitment and hemimethylated dyad production.
One oxygen and ketoacid per methyl loss, rapid nuclear exchange and
buffered Fe(II). Receptor synthesis and assembled loss stay with SCF.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_bbox1 as carbon, l07_kdm4a as k36
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_k36_kdm2a import released
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_kdm2a import receptor
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l12_dnmt3b import empty
from runs.nuclear_inventory import cell, nucleus


class IslandBinding(NucleosomeContact):
    source = "PMID 20417597. Borrow 1/(U T) association and 2 T dwell from nuclear readers."


class IslandOxidation(Component):
    source = (
        "Q9Y2K7 RHEA:42032. Borrow l07_k36_cycle saturating 0.5/T rate "
        "and 1 U half-scales. Assume the bulk me2 fraction represents "
        "encounters near occupied dyads."
    )
    bound: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.5 / T, nonnegative=True)
    erase = cycle(
        rate=activity * bound * di / (di + 1 * U) * keto / (keto + 1 * U)
        * oxygen / (oxygen + 1 * U),
        per_cycle=[move(1, di, mono), move(1, keto, succinate), spend(1, oxygen),
                   form(1, gas), form(1, carbon)], publish_extent=True,
    )


bound = cell.stock(nucleus, "kdm2a_unmodified_cpg", U)
start: dict[Stock, Quantity] = {bound: 0 * U}
binding = IslandBinding(reader=receptor, free=empty, bound=bound)
writer = IslandOxidation(
    bound=bound, di=k36.me2, mono=k36.me1, keto=carbon.keto, oxygen=oxygen,
    succinate=carbon.succinate, gas=carbon.gas, carbon=released,
)
parts: tuple[Component, ...] = (
    binding, writer, RemodelerAccess(pool=receptor).named("free_kdm2a_access"),
)
