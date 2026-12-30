"""Human-GEM MAR03206, P24752 RHEA:30721. HSD17B10 Q99714
oxidizes the isoleucine branch ECHS1 product. Compete for
matrix ACAT1 using the same reference denominator in both C4
directions. Keep the C5 cleavage forward in this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_acat1 import active, acetoacetyl, branched, acetyl_coa, coa
from runs.contributions.l10_hsd17b10 import active as dehydrogenase, nad, nadh
from runs.contributions.l10_propionyl import propionyl
from runs.contributions.l11_acadsb import product


class BranchedCleavage(Component):
    source = (
        "Borrow dilute C8 oxidation rate with buffered protons. "
        "Assume equal C4 and C5 1 U midpoints and 1/T ACAT1 "
        "turnover at the KCl reference, salt factor one."
    )
    enzyme: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    propionyl: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # ACAT1 P24752, human apparent Km 20 uM for CoA, PMID 17371050.
    # Assume 100 micromolar per U for coa. Replace the assumed midpoint and retain the limiting rate.
    apparent_acat1_free = parameter(0.2 * U, within=(1e-8, 100000))
    oxidize = cycle(rate=activity * enzyme * hydroxy * oxidized,
                    per_cycle=[move(1, hydroxy, keto), move(1, oxidized, reduced)],
                    publish_extent=True)
    split = cycle(rate=turnover * tetramer * free / (apparent_acat1_free + free) * keto / (1 * U + keto + competitor),
                  per_cycle=[spend(1, keto), spend(1, free), form(1, acetyl), form(1, propionyl)],
                  publish_extent=True)


# One C5 and one free CoA become one C2 for citrate and one C3
# for PCC. Count the NADH formed even while the C5 ester waits.
parts: tuple[Component, ...] = (
    BranchedCleavage(enzyme=dehydrogenase, hydroxy=product, keto=branched, oxidized=nad,
                     reduced=nadh, tetramer=active, competitor=acetoacetyl, free=coa,
                     acetyl=acetyl_coa, propionyl=propionyl),
)
start: dict[Stock, Quantity] = {}
