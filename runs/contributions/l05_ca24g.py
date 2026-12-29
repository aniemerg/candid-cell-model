"""Human-GEM MAR12167, cholate C24 acyl glucuronide. Replace
the catalog's UGT2A1 assignment with the more active UGT2A2 in
recombinant human CA-24G comparisons (PMID 23756265). In vivo
contribution unresolved. Use a conditional ER cohort and a pulse
of unconjugated cholate accessible after uptake. Follow l08_thyroxine
rapid substrate access and product return, with luminal UDP-GlcA
from SLC35D1 and UDP returned to ENTPD5. Exclude glycocholate.

Compare T4 conjugation and UDP recycling with varying cholate supply.
Count one cholate and one glucuronate per CA-24G, one UDP released.
Assume acyl glucuronide persists over the short observation interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc35d1 import lumen
from runs.contributions.l02_uggt2 import udp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CholateConjugation(Component):
    source = (
        "PMC3815633 reports low apparent affinity for cholate. Assume "
        "a 1 mM midpoint at 100 micromolar/U, with l08_thyroxine "
        "1/T turnover at saturating acceptor and unit luminal donor."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    conjugate: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    midpoint = parameter(10 * U, within=(0.001, 1000))
    esterify = cycle(rate=activity * enzyme * donor * acid / (midpoint + acid),
                     per_cycle=[move(1, acid, conjugate), move(1, donor, released)], publish_extent=True)


active = cell.stock(cytosol, "er_active_ugt2a2", U)
cholate = cell.stock(cytosol, "cholate", U)
ca24g = cell.stock(cytosol, "cholate_24_glucuronide", U)
parts: tuple[Component, ...] = (
    CholateConjugation(enzyme=active, acid=cholate, donor=lumen, conjugate=ca24g, released=udp),
    synthesis(active, 0 * U / T, source="Optional ER enzyme supply initially off."),
    degradation(active, 0.1 / T, source="Borrow UGT1A3 effective 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, cholate: 0 * U, ca24g: 0 * U}
