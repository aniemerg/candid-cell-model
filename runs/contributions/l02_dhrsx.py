"""Oxidize free polyprenol from chain synthesis or a supplied pulse.

Q8N5I4 RHEA:80719, PMID 38821050. Use the same active DHRSX stock
as for later dolichal reduction. Assume rapid ER access from lipid
droplets, cytosolic cofactor availability and buffered protons. Default
to NAD+ oxidation, leaving the secreted pool out. Do not seed the
same chains in l02_dolichol's de novo route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, proportional, share
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_srd5a3 import dhrsx, polyprenal, nadp, nadph
from runs.contributions.l02_dolichol import polyprenol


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
    # RHEA:80723, PMID 38821050. NADP+ oxidation is supported in
    # vitro. Keep access off under the usual reducing NADP pool.
    # For a mixed-donor comparison give the alternate cofactor a
    # fraction of oxidation capacity with the same turnover scale.
    # The fraction is an allocation assumption, not a redox ratio.
    alt_oxidized: Stock = reads_amount(U)
    alt_reduced: Stock = reads_amount(U)
    fraction = parameter(0, within=(0, 1))
    half_alt = parameter(0.93 * U, within=(0.001, 1000))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(alcohol, capacity=ceiling * alcohol, grant=proportional)
    half = parameter(0.57 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=(1 - fraction) * activity * enzyme * oxidized * alcohol / (half + alcohol),
                    per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)],
                    publish_extent=True)


    alternative = cycle(rate=fraction * activity * enzyme * alt_oxidized * alcohol / (half_alt + alcohol),
                        per_cycle=[move(1, alcohol, aldehyde), move(1, alt_oxidized, alt_reduced)],
                        publish_extent=True)


route = PolyprenolOxidation(enzyme=dhrsx, alcohol=polyprenol, aldehyde=polyprenal,
                           oxidized=nad, reduced=nadh, alt_oxidized=nadp, alt_reduced=nadph)
parts: tuple[Component, ...] = (route,)
# Compare SRD5A3 and DOLK extent across DHRSX supply with 0.57 U
# polyprenol, CTP and NADPH. Each completed lipid retains one chain
# and produces one NADH or NADPH while downstream reductions spend two NADPH.
start: dict[Stock, Quantity] = {}
