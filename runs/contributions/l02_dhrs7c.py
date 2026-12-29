"""An optional muscle SR enzyme draws on shared retinol and NAD+.

R03 A6NNS2 rows 7204 (ISS), 7207 (IEA, RHEA:21284), GO:0033017.
PMID 21995425, rabbit skeletal muscle SR, places the catalytic domain
on the myoplasmic face. Borrow topology and retinol oxidation only.
doi:10.1152/ajpcell.00090.2016 reports no detectable change in retinoid
levels in a C2C12 comparison. Treat effective activity as uncertain and
omit the enzyme pulse by default. No inferred calcium-channel response.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MyoplasmicOxidation(Component):
    source = (
        "A6NNS2. Assume access after dissociation from RBP1, with no "
        "direct carrier handoff. Borrow LRAT free-retinol demand at unit "
        "enzyme and cosubstrate. Assume initial net oxidation and buffered "
        "protons. Product counts newly generated retinaldehyde."
    )
    active: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * active * alcohol * oxidized,
        per_cycle=[spend(1, alcohol), spend(1, oxidized), form(1, aldehyde), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "sr_active_dhrs7c", U)
retinal = cell.stock(cytosol, "all_trans_retinal", U)
route = MyoplasmicOxidation(active=active, alcohol=retinol, aldehyde=retinal, oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional pre-existing SR pulse without replenishment."),
    degradation(active, 0.02 / T, source="Borrow l10_serca mean lifetime of 50 T."),
)
# At fixed retinol and PC pulses compare esterification with and without
# enzyme. Include retinal with free, RBP1-bound and esterified equivalents.
start: dict[Stock, Quantity] = {active: 0 * U, retinal: 0 * U}
