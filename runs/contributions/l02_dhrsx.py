"""Begin the resolved dolichol route with a free polyprenol pulse.

Q8N5I4 RHEA:80719, PMID 38821050. Use the same active DHRSX stock
as for later dolichal reduction. Assume rapid ER access from lipid
droplets, cytosolic cofactor availability and buffered protons. Focus
on NAD+ oxidation, leaving the secreted pool out. Do not seed the
same chains in l02_dolichol's lumped de novo route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_srd5a3 import dhrsx, polyprenal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PolyprenolOxidation(Component):
    source = (
        "PMID 38821050 apparent polyprenol Km 5.7 micromolar with 1 mM "
        "NAD+, versus 9.3 micromolar with 1 mM NADP+. For this interfacial "
        "lipid alone assume 10 micromolar per U, giving 0.57 U for NAD+. "
        "Hold that half-point fixed and use illustrative first-order NAD+ "
        "dependence. At 1 U NAD+ match SRD5A3 1/T turnover scale at "
        "saturating lipid. Ignore mixed-substrate occupancy."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    half = parameter(0.57 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=activity * enzyme * oxidized * alcohol / (half + alcohol),
                    per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)],
                    publish_extent=True)


polyprenol = cell.stock(cytosol, "er_polyprenol", U)
route = PolyprenolOxidation(enzyme=dhrsx, alcohol=polyprenol, aldehyde=polyprenal,
                           oxidized=nad, reduced=nadh)
parts: tuple[Component, ...] = (route,)
# Compare SRD5A3 and DOLK extent across DHRSX supply with 0.57 U
# polyprenol, CTP and NADPH. Each completed lipid retains one chain
# and produces one NADH while downstream reductions spend two NADPH.
start: dict[Stock, Quantity] = {polyprenol: 0 * U}
