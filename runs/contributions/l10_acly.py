"""P53396. Cytosolic cleavage of the citrate carrier product.

RHEA:21160 in the citrate-consuming direction. PMID 19286649 direct
radiometric ACLY assay measuring acetyl-CoA, apparent citrate Km
73.8 µM per UniProt. Use 0.738 U at illustrative 100 µM/U. Assume
Mg available. Each six-carbon citrate yields a two-carbon acetyl unit
for acetylation or lipid synthesis and a four-carbon oxaloacetate.
Cytosolic MDH1 (EC 1.1.1.37) can replace the malate exchanged by
SLC25A1 but requires NADH for each return. Protons are buffered.
P40925 RHEA:21432. Adopt the same pH 7, 38 C transformed equilibrium
as MDH2 (PMC11461317, I = 0.25 M, 1 mM Mg). Assume equal activity
scales within this compartment and count net flux only, preserving
both the four-carbon pool and NAD plus NADH before other demands.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa, donor
from runs.contributions.l03_slc25a1 import citrate_c, malate_c
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CitrateCleavage(Component):
    source = (
        "Assume independent 1 U half-saturation for ATP and free CoA "
        "and 1/T ACLY turnover. Model reversible dilute MDH1, borrowing "
        "l03_mdh2 reduction coefficient. Normalize each substrate pair "
        "by one U for the net rate comparison."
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
    equilibrium = parameter(0.000029, nonnegative=True)
    _reduction = keto * reduced / (1 * U)
    _oxidation = equilibrium * malate * oxidized / (1 * U)
    oxidize = cycle(
        rate=activity * reductase * (1 * U) * downhill.of(_oxidation, _reduction),
        per_cycle=[move(1, malate, keto), move(1, oxidized, reduced)],
        publish_extent=True,
    )
    reduce = cycle(
        rate=activity * reductase * (1 * U) * downhill.of(_reduction, _oxidation),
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


from runs.protein_lifetimes import lifetime as measured_lifetime

life_acly = measured_lifetime("ACLY", acly)
parts = life_acly.renew(parts)
start.update(life_acly.start)


life_mdh1 = measured_lifetime("MDH1", mdh1)
parts = life_mdh1.renew(parts)
start.update(life_mdh1.start)
