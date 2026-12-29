"""Human-GEM MAR02205 RHEA:35328. Ohno et al. PMC2973002
human elongases in HEK293T membranes support ELOVL1 use of
saturated C20 and C22 substrates. Start with ER ELOVL3 pathway
output. Reuse the two downstream reductases and HACD2. Each
C24 from C20 consumes two malonyl and four NADPH, releasing two
CO2 and two free CoA. Compare SCD substrate at fixed PPAR-gamma
as the second round competes with earlier malonyl use.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l10_elovl2 as er
from runs.contributions.l05_c20_er import c20
from runs.contributions.l10_elovl5 import AdrenoylFormation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SaturatedExtension(AdrenoylFormation):
    source = (
        "PMC2973002. Assume dilute combined occupancy for both rounds "
        "at the common ER scale of 1 T per step at unit inputs. "
        "Ignore ceramide synthase coupling until product transfer."
    )


active = cell.stock(cytosol, "er_active_elovl1", U)
c22 = cell.stock(cytosol, "docosanoyl_coa", U)
c24 = cell.stock(cytosol, "tetracosanoyl_coa", U)


def extend(length, chain, product):
    keto, hydroxy, trans = (
        cell.stock(cytosol, f"er_{stage}_c{length}_saturated_path_coa", U)
        for stage in ("oxo3", "hydroxy3r", "trans2")
    )
    ends = SaturatedExtension(
        elongase=active, reductase=er.tecr, chain=chain, extender=er.malonyl,
        keto=keto, free=er.coa, co2=er.gas, trans=trans, product=product,
        donor=er.nadph, spent=er.nadp,
    ).named(f"elovl1_c{length}")
    middle = er.ElongationMiddleSteps(
        reductase=er.hsd, dehydratase=er.hacd2, reduced=er.nadph, oxidized=er.nadp,
        keto=keto, hydroxy=hydroxy, enoyl=trans,
    ).named(f"elovl1_middle_c{length}")
    return (ends, middle), {s: 0 * U for s in (keto, hydroxy, trans, product)}


first, early = extend(22, c20, c22)
second, late = extend(24, c22, c24)
parts: tuple[Component, ...] = (
    *first, *second,
    synthesis(active, 0.1 * U / T, source="Borrow ELOVL2 baseline ER supply."),
    degradation(active, 0.1 / T, source="Assume ELOVL2 model lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, **early, **late}
