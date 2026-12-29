"""ER CCTbeta2 competes with CCTalpha and PHOSPHO1.

For equal choline kinase input compare free choline regenerated and
CDP-choline used by CEPT1, counting one CTP consumed per PPi released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_chkb import phosphocholine
from runs.contributions.l12_cept1 import cdp_choline
from runs.contributions.l12_sgpl1 import ctp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ERActivation(Component):
    source = (
        "Q9Y5K3 RHEA:18997. PMID 10480912 human tissue expression, ER "
        "localization and in vitro beta2 activity. Use membrane-active "
        "dimer equivalents, borrowing PCYT1A kinetics at unit inputs. "
        "Assume buffered Mg and H+, no nuclear exchange or XBP1s dependence."
    )
    enzyme: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(rate=activity * enzyme * head * donor,
                     per_cycle=[move(1, head, product), spend(1, donor), form(1, released)], publish_extent=True)


active = cell.stock(cytosol, "er_active_pcyt1b_beta2_dimer", U)
parts: tuple[Component, ...] = (
    ERActivation(enzyme=active, head=phosphocholine, donor=ctp, product=cdp_choline, released=ppi),
    synthesis(active, 0 * U / T, source="Optional beta2-expressing cohort."),
    degradation(active, 0.1 / T, source="Borrow PCYT1A free lifetime of 10 T for active loss."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
