"""Peroxisomal DAO turns glycine back into glyoxylate against AGXT.

Reactome R-HSA-389821, peroxisomal matrix, catalyst DAO P14920.
PMID 16616139, recombinant human enzyme at 25 C and pH 8.5: glycine
Km 180 mM and kcat 0.9 per second, against 1.3 mM and 5.2 per second
for D-alanine (UniProt P14920 kinetics). Glycine is a poor substrate
that matters where it is abundant and DAO is expressed, as in kidney.

Reuse the optional renal DAO cohort of l08_dao and the peroxisomal
glycine that AGXT makes. Limits. DAO abundance, peroxisomal oxygen,
the weak glycine binding, and D-alanine, which holds the same site
far more tightly. Next uses. Glyoxylate returns to AGXT, which
spends another alanine to make glycine again, so the pair turns
alanine and oxygen into pyruvate, ammonium and peroxide. Peroxide
goes to catalase. Glycine oxidized here is withheld from BAAT
conjugation and from export to the cytosol.

Compare glyoxylate, alanine use and catalase flux at 0 and 1 U DAO
with a glycine load, then add D-alanine. One C2 skeleton per glycine
or glyoxylate, one nitrogen to ammonium and one O2 to peroxide per
turnover. FAD is retained. Water is buffered. Implemented from the
equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_catalase import oxygen, peroxide
from runs.contributions.l05_ddo import ammonium
from runs.contributions.l08_dao import active, local as d_alanine
from runs.contributions.l12_agxt import gly, glyoxylate


class GlycineOxidation(Component):
    source = (
        "R-HSA-389821, PMID 16616139. Keep the 1 mM/U and the linear "
        "oxygen dependence of l08_dao. Measured Km gives a 180 U half "
        "point. Scale the l08_dao maximum of 1/(U T) by the measured "
        "kcat ratio 0.9/5.2 to 0.17/(U T). Both ratios are measured in "
        "vitro. The base scale stays illustrative. D-alanine competes "
        "with the 0.9 U half point used in l08_dao. Glycine occupancy is "
        "too weak to slow D-alanine turnover there, so l08_dao is left "
        "unchanged. The enzyme is read and retained."
    )
    enzyme: Stock = reads_amount(U)
    glycine: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    half = parameter(180 * U, within=(0.001, 1000))
    competitor_half = parameter(0.9 * U, within=(0.001, 1000))
    activity = parameter(0.17 / (U * T), nonnegative=True)
    convert = cycle(
        rate=activity * enzyme * oxygen * glycine
             / (half * (1 + competitor / competitor_half) + glycine),
        per_cycle=[move(1, glycine, product), move(1, oxygen, peroxide), form(1, nitrogen)],
        publish_extent=True,
    )


# No new stock. Peroxisomal glycine, glyoxylate, oxygen and DAO keep their
# owners, starting amounts and sharing policies.
parts: tuple[Component, ...] = (
    GlycineOxidation(enzyme=active, glycine=gly, product=glyoxylate, nitrogen=ammonium,
                     oxygen=oxygen, peroxide=peroxide,
                     competitor=d_alanine).named("l10_dao_glycine_oxidation"),
)
start: dict[Stock, Quantity] = {}
