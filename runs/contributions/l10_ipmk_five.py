"""MAR10067 RHEA:77144. Compare IPPK delivery as miR-137 changes
PTEN supply. One inositol ring cycles through cytosolic Ins(1,4,5,6)P4
and back. Net ATP becomes ADP plus Pi. l10_itpk1_branch owns INPP5A,
ITPK1 routing and nuclear IPMK activity on Ins(1,3,4,6)P4. Keep
nuclear Ins(1,4,5,6)P4 separate from this cytosolic substrate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_frk import protein, marked
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_itpk1 import five
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SolubleInositolRoute(Component):
    source = (
        "PMID 11418101 recombinant PTEN IP5 3-phosphatase. Assume "
        "rapid exchange and equal activity of PTEN forms as l05_frk. "
        "Use 0.1/T at saturation for this side activity at low PIP3. "
        "PMID 16293229 human IPMK converts Ins(1,4,5,6)P4 to IP5. "
        "Assume 1 U midpoints and 0.5/T at unit ATP for 3-kinase. "
        "Buffer water and Mg."
    )
    phosphatase: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    release = parameter(0.1 / T, nonnegative=True)
    addition = parameter(1 / (U * T), nonnegative=True)
    # MAR06573 RHEA:17718 proposes 6-phosphorylation of IP3.
    # Assume 5% of nominal turnover on this minor branch.
    minor = parameter(0.05, within=(0, 1))
    _sites = addition * kinase * atp / (1 * U + signal + alternative)
    initial6 = cycle(rate=minor * _sites * signal,
                     per_cycle=[move(1, signal, alternative), move(1, atp, adp)], publish_extent=True)
    position3 = cycle(rate=0.5 * _sites * alternative,
                      per_cycle=[move(1, alternative, product), move(1, atp, adp)], publish_extent=True)
    remove3 = cycle(rate=release * (phosphatase + protected) * product / (1 * U + product),
                    per_cycle=[move(1, product, alternative), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ipmk", U)
alternative = cell.stock(cytosol, "inositol_1456_tetrakisphosphate", U)
# Newly supplied IPMK must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ipmk
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ipmk_location
from runs.nuclear_inventory import cell as ipmk_inventory
from runs.contributions.l09_turnover import Access as ipmk_access
ipmk_unloaded = ipmk_inventory.stock(ipmk_location, "ipmk_unloaded", U)
ipmk_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    SolubleInositolRoute(phosphatase=protein, protected=marked, kinase=active, signal=ip3,
                         alternative=alternative, product=five, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(ipmk_unloaded, 0.01 * U / T, source="Assume 0.1 U soluble sites separate from nuclear IPMK."),
    degradation(ipmk_unloaded, ipmk_retirement, source="Borrow ITPK1 mean lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U, alternative: 0 * U}
start[ipmk_unloaded] = 0 * U
parts = (*parts,
    ipmk_access(pool=ipmk_unloaded).named("bl_ipmk_unloaded_access"),
    ipmk_access(pool=active).named("bl_ipmk_competent_access"),
)
