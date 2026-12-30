"""Nuclear NUDT5 drains a rapidly exchanging free ADP-ribose pulse.

Q9UKK9 RHEA:10412 and PMID 17052728 support Mg-dependent hydrolysis
by human homodimer. Assume fast nuclear pore exchange of free ADP-ribose,
AMP and ribose 5-phosphate with l05_adprm. Only unmodified linear
ADP-ribose participates. Exclude acetyl-ADP-ribose and the distinct
pyrophosphate-dependent ATP-producing regime.

Compare 0 and 0.25 U mature nuclear dimers at 0.5 U ADP-ribose.
Follow TRPM2 ligand availability and PRPS1 substrate supply. Sum both
hydrolase extents for total ADP-ribose consumption and gross AMP and
pentose production. Downstream consumption can mask net increases.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions.l05_adprm import adpr, r5p
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class NudtHydrolysis(Component):
    source = (
        "Q9UKK9, PMID 21389046. Apparent Km 1.9 µM ADP-ribose at pH 8.0 "
        "maps to 0.19 U at an assumed 10 µM per U. No correction for nuclear "
        "pH. Borrow ADPRM 1/T effective turnover per active dimer. Water, "
        "protons and magnesium buffered."
    )
    dimer: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    pentose: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    half = parameter(0.19 * U, within=(0.001, 1000))
    capacity = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=capacity * dimer * sugar / (half + sugar),
        per_cycle=[spend(1, sugar), form(1, pentose), form(1, nucleotide)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "mg_nudt5_dimer", U)
start: dict[Stock, Quantity] = {active: 0 * U}
reaction = NudtHydrolysis(dimer=active, sugar=adpr, pentose=r5p, nucleotide=amp)
parts: tuple[Component, ...] = (
    reaction, RemodelerAccess(pool=adpr).named("linear_adpr_access"),
    pt.synthesis(active, 0 * U / T, source="Optional mature NUDT5 dimer supply."),
    pt.degradation(active, 0.1 / T, source="Borrow ADPRM 10 T effective lifetime."),
)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l07_nudt5_active_access"),
)
