"""Q96SZ5 ADO, RHEA:14409. Follow a cytosolic cysteamine pulse.

PMID 29752763 reports cysteamine Km 3.4 mM per UniProt. Do not
transfer the RGS4 peptide value to this substrate. Assume active
ferrous enzyme and buffered protons. Each sulfur reaches hypotaurine
after one O2. Conversion on to taurine requires the second O2 and NADPH
already accounted by l02_csad. Keep matrix taurine separate.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l02_csad import intermediate
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CysteamineOxidation(Component):
    source = (
        "Assume dilute cysteamine and oxygen, using the FMO1 reference "
        "of 1 U/T at unit inputs. No cytosolic U to mM calibration."
    )
    enzyme: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * thiol * oxidant,
        per_cycle=[spend(1, thiol), spend(1, oxidant), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_fe_ado", U)
thiol = cell.stock(cytosol, "cysteamine", U)
reaction = CysteamineOxidation(enzyme=active, thiol=thiol, oxidant=oxygen, product=intermediate)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, thiol: 0 * U}
