"""PMID 11502259 brain PSD-95:SPAR:NMDA receptor complex.
Use the open receptor-associated DLG4 GK pool. Test competition
with GKAP at matched MARK1 by following SHANK1 docking. A retained
SPAR counts once for DLG4 and NR2B as well. O43166 RAP2A activity
is modeled only for local substrate, as a single GTP-loaded pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_tbc1d30 import TbcThirtyReset
from runs.contributions.l04_brf1_ywhab import AdaptorProtection
from runs.contributions.l08_dlg4 import retained
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GkRecruitment(AdaptorProtection):
    source = (
        "Assume one SPAR at an open GK site and exclusive occupancy "
        "until release. Use 1 T at unit inputs and 2 T residence."
    )


class RapTwoReset(TbcThirtyReset):
    source = (
        "O43166, PMID 18094260. Borrow 1/T hydrolysis at 1 U localized "
        "GAP for dilute substrate. Each RAP2A retains GDP and releases Pi."
    )


free, bound, loaded, reset = (
    cell.stock(cytosol, name, U) for name in (
        "free_sipa1l1", "nr2b_dlg4_sipa1l1", "postsynaptic_rap2a_gtp", "postsynaptic_rap2a_gdp",
    )
)
parts: tuple[Component, ...] = (
    GkRecruitment(available=free, substrate=retained, protected=bound),
    RapTwoReset(gap=bound, loaded=loaded, reset=reset, pi=phosphate_c),
    Access(pool=free).named("sipa1l1_access"),
    # PDZ-GEF1 (l06_rap2a) and RASGEF1A (l08_rasgef1a) both draw RAP2A-GDP.
    Access(pool=reset).named("rap2a_gdp_access"),
    synthesis(free, 0 * U / T, source="Optional postsynaptic SPAR supply."),
    degradation(free, 0.1 / T, source="Assume free GAP lifetime 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, bound, loaded, reset)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_sipa1l1 = measured_lifetime("SIPA1L1", free)
parts = life_sipa1l1.renew(parts)
start.update(life_sipa1l1.start)
