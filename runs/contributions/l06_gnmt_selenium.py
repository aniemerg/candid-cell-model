"""R-HSA-2408544, Se-adenosylselenomethionine is converted to the
selenium analogue of S-adenosylhomocysteine by a methyltransferase, with
GNMT named as the catalyst. l06_ahcy_selenium hydrolyses that analogue
to selenohomocysteine and lumped everything before it into an inlet;
this resolves the step just above, so the inlet now arrives one stage
earlier and the methyl transfer is explicit.

What limits the step: the tetrameric GNMT sites of l08_gnmt, shared with
the sulfur reaction that makes sarcosine from SAM, and cytosolic
glycine, the methyl acceptor, which that reaction and the glycine
charging and conjugation routes of this cell also draw on. How the
product is used next: the selenium analogue is the substrate AHCY
hydrolyses in l06_ahcy_selenium, giving selenohomocysteine for CTH and
SCLY (l10_cth_sec) and so free selenocysteine for the selenoprotein
machinery; the sarcosine formed joins the pool DMGDH fills, and each
transfer spends one glycine exactly as the sulfur reaction does.

The steps above this one, dietary selenomethionine and its adenosylation
by MAT, stay lumped into the inlet here, which is zero by default. The
selenium analogue is kept apart from the sulfur SAM pool, and GNMT is
assumed to accept it with the same kinetics, which is the main
assumption and the replaceable part.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, move, parameter, reads_amount
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_ahcy_selenium import substrate as analogue
from runs.contributions.l08_gnmt import product as sarcosine, sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SelenoMethylTransfer(Component):
    source = (
        "R-HSA-2408544 with PMID 1711890 as its reference and GNMT as "
        "the listed catalyst, as recalled and not re-read here: the "
        "selenium analogue of SAM is a methyl donor for the same "
        "transferases, which is how ingested selenomethionine enters "
        "the transsulfuration route. No selenium kinetics are taken "
        "from it. Borrowed unchanged from the sulfur reaction in "
        "l08_gnmt: 1/T per accessible site, the 1220 U glycine and "
        "28.1 U donor half points on its 10 micromolar per U scale, "
        "buffered protons and no folate inhibition. Assumed: GNMT "
        "treats the selenium donor like SAM, with one glycine "
        "methylated and one analogue left per transfer, and a 0 U/T "
        "default inlet standing for dietary selenomethionine and its "
        "adenosylation."
    )
    sites: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    intake = parameter(0 * U / T, nonnegative=True)
    kg = parameter(1220 * U, within=(0.001, 10000))
    km = parameter(28.1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    enter = flow(source=external("dietary_selenomethionine"), target=donor, rate=intake,
                 publish_total=True)
    transfer = cycle(rate=turnover * sites * gly / (kg + gly) * donor / (km + donor),
                     per_cycle=[move(1, gly, product), move(1, donor, spent)],
                     publish_extent=True)


# Owned here: the selenium analogue of SAM. The GNMT sites and sarcosine
# keep their owner (l08_gnmt), cytosolic glycine keeps l05_shmt1, and the
# selenium analogue of SAH keeps l06_ahcy_selenium with its policy there.
donor = cell.stock(cytosol, "se_adenosylselenomethionine", U)
parts: tuple[Component, ...] = (
    SelenoMethylTransfer(sites=sites, gly=glycine, product=sarcosine, donor=donor,
                         spent=analogue).named("l06_gnmt_selenium_transfer"),
    Access(pool=donor).named("l06_se_adenosylselenomethionine_access"),
)
# Switch this inlet on instead of the one in l06_ahcy_selenium to drive
# the selenium arm from the methionine cycle rather than from its product.
start: dict[Stock, Quantity] = {donor: 0 * U}
