"""P53396. Cytosolic cleavage of the citrate carrier product.

RHEA:21160 in the citrate-consuming direction. PMID 19286649 direct
radiometric ACLY assay measuring acetyl-CoA, apparent citrate Km
73.8 µM per UniProt. Use 0.738 U at illustrative 100 µM/U. Assume
Mg available. Each six-carbon citrate yields a two-carbon acetyl unit
for acetylation or lipid synthesis and a four-carbon oxaloacetate.
Cytosolic MDH1 (EC 1.1.1.37) can replace the malate exchanged by
SLC25A1 but requires NADH for each return. Protons are buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l03_slc25a1 import citrate_c, malate_c
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CitrateCleavage(Component):
    source = (
        "Assume independent 1 U half-saturation for ATP and free CoA "
        "and 1/T ACLY turnover. Model the reductive MDH1 pulse at low "
        "oxaloacetate and appreciable NADH, borrowing l03_mdh2 reverse "
        "coefficient. Omit oxidation of returning malate during this pulse."
    )
    lyase: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    citrate: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    malate: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    split = cycle(
        rate=turnover * lyase * citrate / (0.738 * U + citrate)
        * carrier / (1 * U + carrier) * atp / (1 * U + atp),
        per_cycle=[spend(1, citrate), form(1, keto), move(1, carrier, acetyl),
                   move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    reduce = cycle(
        rate=activity * reductase * keto * reduced,
        per_cycle=[move(1, keto, malate), move(1, reduced, oxidized)],
        publish_extent=True,
    )


acly = cell.stock(cytosol, "active_acly", U)
mdh1 = cell.stock(cytosol, "active_mdh1", U)
oaa = cell.stock(cytosol, "oxaloacetate", U)
route = CitrateCleavage(
    lyase=acly, reductase=mdh1, citrate=citrate_c, carrier=coa, acetyl=donor,
    keto=oaa, atp=atp_c, adp=adp_c, pi=phosphate_c, malate=malate_c, reduced=nadh, oxidized=nad,
)
parts: tuple[Component, ...] = (
    route,
    *(p for e in (acly, mdh1) for p in (
        synthesis(e, 0.1 * U / T, source="Assume balanced delivery at 1 U active enzyme."),
        degradation(e, 0.1 / T, source="Assume mean lifetime of 10 T."),
    )),
)
start: dict[Stock, Quantity] = {acly: 1 * U, mdh1: 1 * U, oaa: 0 * U}
