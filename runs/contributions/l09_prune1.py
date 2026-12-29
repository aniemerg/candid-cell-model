"""Human PRUNE1 acting on P4 and P3 in a finite cytosolic pulse.

R03 Q86TP1 row 514220 RHEA:14157. Tammenkoski et al., Biochemistry
47 (2008) p 9710 Table 1, human enzyme with 2 mM Mg2+: P3 kcat 13/s,
Km 2.2 micromolar, P4 3.4/s and 19 micromolar. PPi hydrolysis was
negligible under those assay conditions. Stop at PPi. Assume sequential
terminal release with free P3 able to rebind the shared active sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ShortPolyphosphate(Component):
    source = (
        "Borrow Mg-dependent turnover and Km ratios only. Assume P3 Km "
        "maps to 1 U in a fixed volume and saturated P3 turnover to 1/T. "
        "Use competitive Michaelis kinetics with buffered magnesium."
    )
    enzyme: Stock = reads_amount(U)
    p4: Stock = reads_amount(U)
    p3: Stock = reads_amount(U)
    p2: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k3 = parameter(1 * U, within=(0.0001, 10000))
    k4 = parameter((19 / 2.2) * U, within=(0.0001, 10000))
    turnover = parameter(1 / T, nonnegative=True)
    relative = parameter(3.4 / 13, nonnegative=True)
    shorten = cycle(
        rate=turnover * relative * enzyme * p4 / (k4 + p4 + k4 * p3 / k3),
        per_cycle=[spend(1, p4), form(1, p3), form(1, pi)], publish_extent=True,
    )
    finish = cycle(
        rate=turnover * enzyme * p3 / (k3 + p3 + k3 * p4 / k4),
        per_cycle=[spend(1, p3), form(1, p2), form(1, pi)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_prune1", U)
p4 = cell.stock(cytosol, "inorganic_tetraphosphate", U)
p3 = cell.stock(cytosol, "inorganic_triphosphate", U)
route = ShortPolyphosphate(enzyme=enzyme, p4=p4, p3=p3, p2=ppi, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(enzyme, 0.1 * U / T, source="Synthetic replacement at 1 U."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T lifetime relative to 4 T pulse."),
)
# Add P4 at fixed P3 for competition. Count one shared Pi per extent
# and one two-phosphorus PPi per finish. No implied basal polyP abundance.
start: dict[Stock, Quantity] = {enzyme: 1 * U, p4: 0 * U, p3: 0 * U}
