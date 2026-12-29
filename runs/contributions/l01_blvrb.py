"""Compare IYD loading under a fixed riboflavin pulse with BLVRB on or off.

Count oxidized plus reduced free FMN and both IYD-bound states against
initial flavin and RFK extent. Each BLVRB event also exchanges NADPH for
NADP. Stop at reduced flavin before reoxidation or electron transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l08_riboflavin import fmn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FlavinReduction(Component):
    source = (
        "P30043 rows 232149/232164, RHEA:21624 reversed with buffered protons. "
        "PMID 7400118 found roughly proportional response across 0.1–1 µM "
        "FMN in a coupled human erythrocyte assay. Borrow the dilute regime "
        "only, as the measured output was heme reduction. Assume 1/T per site "
        "at unit FMN and NADPH as for BLVRA and a shared FMN ceiling twice "
        "that rate. Exclude NADH and alternative flavins."
    )
    enzyme: Stock = reads_amount(U)
    flavin: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(flavin, capacity=ceiling * flavin, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(
        rate=activity * enzyme * flavin * donor,
        per_cycle=[move(1, flavin, reduced), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_blvrb", U)
fmnh2 = cell.stock(cytosol, "free_fmnh2", U)
reaction = FlavinReduction(enzyme=active, flavin=fmn, reduced=fmnh2, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume steady replacement of 1 U BLVRB."),
    degradation(active, 0.05 / T, source="Borrow BLVRA illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, fmnh2: 0 * U}
