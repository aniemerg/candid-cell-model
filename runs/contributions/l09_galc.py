"""P54803 RHEA:14297. UniProt reports Km 10 micromolar for
N-acyl-beta-D-galactosylsphingosine with GALC purified from human
urine (PMID 8399327). Lysosomal membrane presentation and volume
are unknown, so use a scenario half-response in lipid equivalents.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_gba3 import galactose
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_arsa import product
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GalCerSalvage(Component):
    source = (
        "Assume sufficient saposin A, water and acidic lumen. Match "
        "ARSA 1 U half-response and 1/T turnover. PMID 2268262 rat "
        "liver lysosome hexose competition motivates a hypothetical "
        "1 T effective export delay including rapid mutarotation. "
        "Restrict to net outward flux into a cytosolic galactose sink. "
        "Keep luminal ceramide distinct from the ER pool."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    export_rate = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * substrate / (half + substrate),
                      per_cycle=[spend(1, substrate), form(1, lipid), form(1, sugar)])
    export = flow(source=sugar, target=available, rate=export_rate * sugar)


active = cell.stock(lysosome, "active_galc", U)
lipid = cell.stock(lysosome, "ceramide", U)
sugar = cell.stock(lysosome, "galactose", U)
parts: tuple[Component, ...] = (
    GalCerSalvage(enzyme=active, substrate=product, lipid=lipid, sugar=sugar, available=galactose),
    # ASAH1 in l10_asah1 and the low NAAA activity in l09_naaa_ceramide both
    # take from this pool. One policy, here with its owner.
    Access(pool=lipid).named("lysosomal_ceramide_access"),
    synthesis(active, 0.05 * U / T, source="Assume mature supply matching ARSA."),
    degradation(active, 0.05 / T, source="Borrow 20 T ARSA lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, lipid: 0 * U, sugar: 0 * U}
