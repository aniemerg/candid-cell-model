"""Bridge cortical PAR3 to an actin-associated CDH1 contact via p100.

Q9Y2J4, PMID 28842668 epithelial p100 AMOTL2/E-cadherin association
and radial actin organization. PMC5548744 supports PAR3 association.
Test sequential recruitment to the existing cortical PAR3 fraction.
Vary p100 and compare MARK2 phosphorylation and vinculin retention.
Count both complexes toward PAR3 and p100. The bridge additionally
retains CDH1, p120, CTNNB1 and CTNNA1. Actin remains the nondepleting
contact proxy of both parent processes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cdh1_actin import strong
from runs.contributions.l02_polarity import cortex
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RadialContact(Component):
    source = (
        "Assume one long isoform per PAR3 followed by one strong "
        "contact. Assume reversal before MARK2 or vinculin access. "
        "Borrow 1 T encounters and 2 T PAR3 residence, and 10 T "
        "vinculin protection scale for the joint residence. No "
        "macroscopic force or direct cadherin binding inferred."
    )
    cortical: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    recruit = cycle(rate=capture * cortical * adapter,
                    per_cycle=[move(1, adapter, pair), spend(1, cortical)])
    split = cycle(rate=off * pair, per_cycle=[move(1, pair, adapter), form(1, cortical)])
    attach = cycle(rate=capture * pair * junction,
                   per_cycle=[move(1, pair, bridge), spend(1, junction)])
    detach = cycle(rate=release * bridge, per_cycle=[move(1, bridge, pair), form(1, junction)])


adapter, pair, bridge = (cell.stock(cytosol, name, U) for name in
                         ("p100_amotl2", "p100_par3", "p100_par3_cdh1_catenins"))
parts: tuple[Component, ...] = (
    RadialContact(cortical=cortex, adapter=adapter, pair=pair, junction=strong, bridge=bridge),
    Access(pool=pair).named("p100_par3_access"),
)
# PMID 35579278 hepatocyte total (23800 copies/cell) does not fix local p100 input.
start: dict[Stock, Quantity] = {adapter: 0 * U, pair: 0 * U, bridge: 0 * U}
