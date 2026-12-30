"""One L-2-hydroxyglutarate pulse at the inner membrane's matrix face.

R03 Q9H9P8 rows 691236 (IDA) and 691239 (IEA). PMID 8241290 supports
dehydrogenase activity in human liver. The generic acceptor in RHEA:21252
is uncertain in humans. PMID 42203459 reports transfer to decylubiquinone
in vitro with Drosophila enzyme. Use the shared quinone pool as a
replaceable cross-species hypothesis, without direct proton pumping.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import alpha_ketoglutarate
from runs.contributions.l10_respiration import ubiquinol, ubiquinone
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LHydroxyglutarateRecovery(Component):
    source = (
        "One two-electron transfer per S isomer oxidized. Treat bound FAD "
        "as part of active enzyme. Borrow the 1/T unit-pool coefficient "
        "from respiratory entry to isolate competition for shared Q. "
        "Linear low-substrate response, with chemical protons buffered."
    )
    active: Stock = reads_amount(U)
    hydroxyacid: Stock = reads_amount(U)
    ketoacid: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # L2HGDH Q9H9P8, human apparent Km 800 uM for L-2-hydroxyglutarate, PMID 16005139.
    # Assume 1000 micromolar per U for l_2_hydroxyglutarate. Retain the original low-substrate slope.
    apparent_l2hgdh_hydroxyacid = parameter(0.8 * U, within=(1e-8, 100000))
    recover = cycle(
        rate=(activity * active * hydroxyacid * oxidized)
                 * apparent_l2hgdh_hydroxyacid / (apparent_l2hgdh_hydroxyacid + hydroxyacid),
        per_cycle=[spend(1, hydroxyacid), spend(1, oxidized),
                   form(1, ketoacid), form(1, reduced)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_l2hgdh", U)
substrate = cell.stock(matrix, "l_2_hydroxyglutarate", U)
recovery = LHydroxyglutarateRecovery(
    active=active, hydroxyacid=substrate, ketoacid=alpha_ketoglutarate,
    oxidized=ubiquinone, reduced=ubiquinol,
)
# Newly supplied L2HGDH must acquire FAD before catalysis.
# The initial competent amount already includes its ligand. bl_cof_l2hgdh
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import matrix as l2hgdh_location
from runs.nuclear_inventory import cell as l2hgdh_inventory
from runs.contributions.l09_turnover import Access as l2hgdh_access
l2hgdh_unloaded = l2hgdh_inventory.stock(l2hgdh_location, "l2hgdh_unloaded", U)
l2hgdh_retirement = 0.05 / T

supply = synthesis(l2hgdh_unloaded, 0.05 * U / T, source="Assume balanced holoenzyme arrival at 1 U.")
loss = degradation(l2hgdh_unloaded, l2hgdh_retirement, source="Assume slow loss over a 20 T mean lifetime.")
# Matrix L-2-hydroxyglutarate is drawn by this repair and by the exit of
# l03_l2hg_exchange.
parts: tuple[Component, ...] = (
    recovery, supply, loss,
    Access(pool=substrate).named("matrix_l_2_hydroxyglutarate_access"),
)
# Compare a 1 U pulse against no added hydroxyacid at fixed TMLHE substrate.
# recover.extent counts gross recovery even as hydroxylation spends it.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U}
start[l2hgdh_unloaded] = 0 * U
parts = (*parts,
    l2hgdh_access(pool=l2hgdh_unloaded).named("bl_l2hgdh_unloaded_access"),
    l2hgdh_access(pool=active).named("bl_l2hgdh_competent_access"),
)
