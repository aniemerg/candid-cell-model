"""Optional ALOX12 branch upstream of hepoxilins.

Compare MAOA oxygen use with and without free arachidonate. Free acid plus
12S-HPETE tracks C20 chains. Each converted chain takes one O2. Neither
arachidonoyl-CoA nor phospholipid is assumed to be free acid.

Free DHA is an alternative substrate of the same site (R-HSA-9020274).
Its oxygenation and products are in l10_alox12_maresin, which imports
the stock declared here so that the two files do not import each other.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PlateletLipoxygenase(Component):
    source = (
        "R03 P18054 rows 190351-8 direct assays, RHEA:10428. "
        "PMC7270147 human platelet-type substrate studies. Prefer this "
        "direct step to inferring downstream epoxide hydrolysis from ISS "
        "190369. Assume competent iron-loaded enzyme and dominant 12S "
        "product. UniProt P18054 reports arachidonate Km 12.6 micromolar "
        "with calcium chloride. Scale the pulse half point to 1 U without "
        "assuming a cell volume. Assume linear oxygen dependence and "
        "one turnover per T at saturating acid and unit O2. "
        "Deng et al. 2014 (PMID 25036362) measured equal kcat/KM for "
        "arachidonate and DHA with recombinant human 12-LOX, and "
        "Freedman et al. 2020 (PMID 32324389) 14.0 per s per micromolar "
        "on DHA. Assume the two acids exclude each other at one site "
        "with the same 1 U half point, so free DHA slows this step."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * oxygen * acid / (acid + competitor + 1 * U),
        per_cycle=[move(1, acid, product), spend(1, oxygen)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_alox12", U)
acid = cell.stock(cytosol, "free_arachidonate", U)
product = cell.stock(cytosol, "free_12s_hpete", U)
# Free DHA starts empty. Release from sn-2 DHA phospholipid is not modeled.
dha = cell.stock(cytosol, "free_docosahexaenoate", U)
reaction = PlateletLipoxygenase(enzyme=enzyme, acid=acid, competitor=dha, oxygen=oxygen, product=product)
supply = synthesis(enzyme, 0 * U / T, source="Supply a finite enzyme pulse with free acid.")
loss = degradation(enzyme, 0.1 / T, source="Assume 10 T mean active lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss, Access(pool=dha).named("l10_free_dha_access"))
start: dict[Stock, Quantity] = {enzyme: 0 * U, acid: 0 * U, product: 0 * U, dha: 0 * U}
