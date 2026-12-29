"""Q9NPB1 RHEA:11080. Human mitochondrial deoxyribonucleotidase.

PMID 16004879 apparent Km 0.30 mM dTMP and 0.16 mM dUMP.
Assume 1 mM per U accessible matrix monophosphate. Model competition
at a shared site with buffered water and metal. Cytosolic TYMS
products do not cross compartments. TK2 can spend ATP on the same
thymidine again, changing availability for deoxycytidine salvage.

R-HSA-109497 NT5M dimer with magnesium (Reactome release 99). The
human structure, PMID 12352955, holds one magnesium in each active
site, and activity needs the metal (PMID 10899995). The metal was
buffered before. Each site now loads one magnesium from the matrix
free pool of l03_pdpr, which SLC41A3 exports and the ATP-Mg carriers
exchange, and only loaded sites hydrolyse. Bound magnesium is counted
out of the free pool. U counts sites, two per dimer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pdpr import mg
from runs.contributions.l05_tk2 import dt, dtmp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixPyrimidineHydrolysis(Component):
    source = (
        "Approximate equal turnover at saturation, 1/T per active "
        "site for detectable recycling over the TK2 pulse. Preserve "
        "each nucleoside sum and release one phosphate per substrate."
    )
    enzyme: Stock = reads_amount(U)
    dtmp: Stock = reads_amount(U)
    dump: Stock = reads_amount(U)
    dt: Stock = reads_amount(U)
    du: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _t = dtmp / (0.30 * U)
    _u = dump / (0.16 * U)
    _common = turnover * enzyme / (1 + _t + _u)
    thymidylate = cycle(rate=_common * _t,
                        per_cycle=[spend(1, dtmp), form(1, dt), form(1, pi)], publish_extent=True)
    deoxyuridylate = cycle(rate=_common * _u,
                           per_cycle=[spend(1, dump), form(1, du), form(1, pi)], publish_extent=True)


class SiteMetalation(Component):
    source = (
        "Assumed. One magnesium per site with a 1 U midpoint, 1 mM "
        "under the l03_pdpr local scaling, and a mean 1 T residence. "
        "No measured affinity for the human enzyme is used."
    )
    apo: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    load = cycle(rate=on * apo * metal,
                 per_cycle=[move(1, apo, holo), spend(1, metal)], publish_extent=True)
    unload = cycle(rate=off * holo, per_cycle=[move(1, holo, apo), form(1, metal)])


active = cell.stock(matrix, "active_nt5m", U)
apo = cell.stock(matrix, "magnesium_free_nt5m", U)
dump = cell.stock(matrix, "dump", U)
du = cell.stock(matrix, "deoxyuridine", U)
route = MatrixPyrimidineHydrolysis(enzyme=active, dtmp=dtmp, dump=dump, dt=dt, du=du, pi=phosphate)
# New sites arrive without metal. At the 1 U reference magnesium half
# of 0.2 U total is loaded, keeping the earlier 0.1 U active sites.
parts: tuple[Component, ...] = (
    route,
    SiteMetalation(apo=apo, metal=mg, holo=active).named("l03_nt5m_magnesium_loading"),
    Access(pool=active).named("l03_loaded_nt5m_access"),
    Access(pool=apo).named("l03_apo_nt5m_access"),
    synthesis(apo, 0.02 * U / T, source="Balance 0.2 U total sites, 0.1 U loaded at reference magnesium."),
    degradation(apo, 0.1 / T, source="Borrow TK2 turnover lifetime of 10 T."),
    degradation(active, 0.1 / T, source="Borrow TK2 turnover lifetime of 10 T."),
)
# Pulse SLC41A3 and compare loaded sites, thymidine recycled to TK2
# and phosphate released. Magnesium on a retired loaded site is not
# returned to the free pool.
start: dict[Stock, Quantity] = {active: 0.1 * U, apo: 0.1 * U, dump: 0 * U, du: 0 * U}
