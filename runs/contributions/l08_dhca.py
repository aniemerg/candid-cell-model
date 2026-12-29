"""MAR01696. PMID 25168382 supports ABCD3 dependence of
human C27 bile acid processing. Follow the activated-ester
bookkeeping of l06_thca_entry rather than assigning direct free
acid translocation. Assume shared ER activation and peroxisomal
stereochemistry with THCA, preserving the absence of 12-alpha OH.
Do not map whole-hepatocyte ABCD3 half-lives onto active dimers.

Compare BAAT taurochenodeoxycholate delivery and ACOT8 access
during a hepatic 25R DHCA pulse at limiting peroxisomal CoA.
Count C27 as C24 plus C3. Ligation releases AMP and PPi,
delivery ADP and Pi. SCPx uses one further local free CoA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_scpx as px, l06_thca_entry as entry
from runs.contributions.l05_thca import BileSideChainShortening
from runs.contributions.l06_baat import cheno
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DihydroxyDelivery(entry.EsterDelivery):
    source = (
        "Transfer the THCA net one ATP per ester and 1/(U² T) "
        "scale to DHCA-CoA under dilute combined occupancy. "
        "Microscopic hydrolysis and any reactivation unresolved."
    )


acid = cell.stock(cytosol, "dhca_25r", U)
outer = cell.stock(cytosol, "dhca_25r_coa", U)
r, s, enoyl, hydroxy, keto = (
    cell.stock(px.peroxisome, "dhca_" + state + "_coa", U)
    for state in ("25r", "25s", "24e_enoyl", "24r_25r_hydroxy", "24_oxo")
)
parts: tuple[Component, ...] = (
    entry.SterolLigation(ligase=entry.ligase, bile=acid, carrier=entry.free_coa, ester=outer,
                         donor=entry.atp_c, spent=entry.amp, phosphate=entry.ppi).named("dhca_ligation"),
    DihydroxyDelivery(transporter=entry.abcd3, outer=outer, inner=r,
                      donor=entry.atp_c, spent=entry.adp_c, pi=entry.phosphate_c),
    entry.SterolOxidation(racemase=entry.amacr, oxidase=entry.acox2, r=r, s=s, product=enoyl,
                          gas=entry.oxygen, oxidant=entry.peroxide).named("dhca_oxidation"),
    Access(pool=s).named("dhca_25s_access"),
    BileSideChainShortening(
        whole=px.dbp.active, hyd=px.hyd, dh=px.dh, intact=px.full, cut=px.cut,
        unsaturated=enoyl, hydroxy=hydroxy, keto=keto, nad=px.dbp.nad,
        nadh=px.dbp.nadh, coa=px.coa, shorter=cheno, propionyl=px.propionyl,
    ).named("dhca_shortening"),
)
start: dict[Stock, Quantity] = {p: 0 * U for p in (acid, outer, r, s, enoyl, hydroxy, keto)}
