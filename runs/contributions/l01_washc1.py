"""CPX-1163 and CPX-1169 ECO:0005547. Compare FAM21C routing of
Commander and Arp2/3 against FAM21A assembly at matched WASHC1.
UniProt C4AMC7 notes uncertainty about functional WASH paralogs.
Allow only a supplied, competent WASH3P-equivalent pulse, with no
assumption of endogenous expression. Use the same assumed 1:1:1:1:1
stoichiometry and order as CPX-1172. Each trio holds one alternative
WASH chain, FAM21C and CCDC53. Closed and exposed add the shared pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l01_arp as arp
from runs.contributions.destinations import filament
from runs.contributions.l01_wash import WashExposure, WashRecruitment
from runs.contributions.l08_commander import mobile, localized
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_washc2a import WashCore, wash as first, ccdc, pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Fam21Targeting(Component):
    source = (
        "Assume rapid endosomal targeting under permissive retromer. "
        "Match l08_commander 1 T unit recruitment through accessible "
        "FAM21 in either state. Use common Commander release."
    )
    closed: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    targeting = parameter(1 / (U * T), nonnegative=True)
    recruit = flow(source=mobile, target=localized,
                   rate=targeting * (closed + exposed) * mobile, publish_total=True)


fam = cell.stock(cytosol, "available_washc2c", U)
alternative = cell.stock(cytosol, "competent_wash3p", U)
trio, closed, exposed, other, latent, open_other = (
    cell.stock(cytosol, name, U) for name in (
        "washc1_fam21c_ccdc53", "cpx1163_closed", "cpx1163_exposed",
        "wash3p_fam21c_ccdc53", "cpx1169_closed", "cpx1169_exposed",
    )
)


def variant(label, chain, partial, inhibited, ready):
    # Borrow CPX-1168 exposure and recruitment scales for equal variant input.
    return (
        WashCore(wash=chain, fam=fam, ccdc=ccdc, trio=partial, pair=pair,
                 closed=inhibited).named(label + "_assembly"),
        Fam21Targeting(closed=inhibited, exposed=ready, mobile=mobile,
                       localized=localized).named(label + "_commander"),
        WashExposure(closed=inhibited, exposed=ready).named(label + "_exposure"),
        WashRecruitment(exposed=ready, filament=filament, free=arp.free,
                        bound=arp.bound).named(label + "_recruitment"),
    )


parts: tuple[Component, ...] = (
    Access(pool=mobile).named("commander_variant_access"),
    Access(pool=first).named("washc1_access"),
    Access(pool=fam).named("washc2c_access"),
    Access(pool=ccdc).named("washc3_access"),
    Access(pool=pair).named("swip_strumpellin_access"),
    *variant("cpx1163", first, trio, closed, exposed),
    *variant("cpx1169", alternative, other, latent, open_other),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (fam, alternative, trio, closed, exposed, other, latent, open_other)
}
