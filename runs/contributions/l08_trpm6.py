"""Q9BX84 RHEA:17989. Optional epithelial TRPM6/7 surface cohort.
PMIDs 18365021 and 24858416 support TRPM6 kinase and TRPM7 serine
phosphorylation. PMID 24385424 supports kinase-dependent relief of
MgATP inhibition in mixed channels. Hypothesis: one effective TRPM7
serine mark confers that relief. Neither the causal site nor the exact
subunit ratio is established. Track preassembled tetramers, assuming
two of each chain, one accessible kinase/acceptor pair per channel.

Compare SLC41A1 exchange at fixed ATP and different initial heteromer
abundance. Count Mg in both pools and one ADP plus a bound phosphate
per modification. Retirement removes the mark with its carrier. MgATP
binding and protons buffered. Ignore reversal over a short inward
electrical drive, other permeants and homomer currents.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l07_slc41a1 import mg_in, mg_out
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Trpm6(Component):
    source = (
        "Use TRPM7 2 mM MgATP inhibition midpoint at 800 µM free Mg "
        "(Demeuse et al., JGP 127:421, Table I) for unmarked channels "
        "at fixed permissive free Mg. Approximate MgATP by bulk ATP at "
        "1 mM/U as in AK6. Assume unit Hill slope, within-complex "
        "marking at 1/T at unit ATP, and maximal Mg entry comparable "
        "to SLC41A1 reference flux. Allow twice unit turnover for access."
    )
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    half = parameter(2 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    permeability = parameter(0.05 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    channels = share(unmarked, capacity=limit * unmarked, grant=proportional)
    access = share(external, capacity=limit * external, grant=proportional)
    modify = cycle(rate=activity * unmarked * donor,
                   per_cycle=[move(1, unmarked, marked), move(1, donor, spent)], publish_extent=True)
    _available = marked + unmarked * half / (half + donor)
    entry = flow(source=external, target=internal, rate=permeability * _available * external,
                 publish_total=True)


channel = cell.stock(cytosol, "surface_trpm6_7", U)
marked = cell.stock(cytosol, "surface_trpm6_7_pser", U)
route = Trpm6(unmarked=channel, marked=marked, donor=atp_c, spent=adp_c, external=mg_out, internal=mg_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(channel, 0 * U / T, source="Optional delivery of mature tetramers."),
    *(degradation(state, 0.05 / T, source="Assume SLC41A1 20 T mean residence.")
      for state in (channel, marked)),
)
start: dict[Stock, Quantity] = {channel: 0 * U, marked: 0 * U}
