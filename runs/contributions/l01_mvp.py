"""EGF-responsive MVP pulse competing with DDR1 for SHP2.

Replace an equal number of PARP4-eligible MVP sites by singly
tyrosine-marked sites, with no second vault supply. Count the
engaged state once each toward SHP2, MVP and phosphate. Compare
DDR1 docking and subsequent nicotinamide formation. No claim about
vault transport. Hepatocyte half-lives in hours do not map to T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_parp4 import sites
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_ddr1 import shp2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MvpEncounter(SkaPairing):
    source = (
        "PMID 15133037, cellular MVP:SHP2 substrate complex. Assume "
        "one effective phosphotyrosine with PARP4 access postponed "
        "until resolution. Borrow PARP4 encounter 1/(U T), off 0.5/T."
    )


class MvpHydrolysis(Component):
    source = (
        "PMID 15133037 in vitro SHP2 dephosphorylation. Assume active "
        "upon docking, hydrolysis 1/T like unit PARP4 transfer. Buffer water."
    )
    engaged: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    vault: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(1 / T, nonnegative=True)
    release = cycle(rate=rate * engaged,
                    per_cycle=[move(1, engaged, vault), form(1, enzyme), form(1, pi)],
                    publish_extent=True)


marked = cell.stock(cytosol, "vault_mvp_ptyr", U)
bound = cell.stock(cytosol, "vault_mvp_ptyr_shp2", U)
parts: tuple[Component, ...] = (
    MvpEncounter(first=marked, second=shp2, pair=bound),
    MvpHydrolysis(engaged=bound, enzyme=shp2, vault=sites, pi=phosphate_c),
    Access(pool=shp2).named("free_shp2_access"),
    Access(pool=bound).named("mvp_shp2_access"),
    synthesis(shp2, 0.0125 * U / T, source="Match 0.25 U free DDR1 partner at steady state."),
    degradation(shp2, 0.05 / T, source="Assume 20 T free lifetime as for PARP4."),
)
start: dict[Stock, Quantity] = {marked: 0 * U, bound: 0 * U}
