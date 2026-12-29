"""P48775 RHEA:24536. Human TDO2 L-tryptophan apparent Km
0.132 mM (PMID 28285122) and 0.135 mM (PMID 25066423).
Use the former, assuming 0.1 mM/U to give 1.32 U, with 1.35 U
an alternative. Assume 1/T per active site at unit oxygen and
saturating tryptophan on the AFMID scale. Keep heme in assembled
enzyme, no allosteric stabilization in this pulse.

Use an optional hepatic cohort. Count one oxygen and tryptophan
per N-formylkynurenine produced. Compare tRNA-Trp charging and
AFMID formate production across TDO2 inputs. Do not add hepatic
total copy estimates to the active-site pool."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l02_afmid import precursor
from runs.contributions.l06_wars1 import trp
from runs.contributions.l10_maoa import oxygen


class TryptophanOxidation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    trp: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    half = parameter(1.32 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=activity * active * oxygen * trp / (half + trp),
                    per_cycle=[move(1, trp, precursor), spend(1, oxygen)], publish_extent=True)


active = cell.stock(cytosol, "holo_tdo2_sites", U)
reaction = TryptophanOxidation(
    active=active,
    trp=trp,
    precursor=precursor,
    oxygen=oxygen,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
