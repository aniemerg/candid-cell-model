"""P09544. At fixed WNT3 and LRP6 vary free FZD9 during
an extracellular WNT2 pulse. Compare WNT3 capture and CK1
recruitment. Count one WNT2, FZD9 and LRP6 per bound unit,
retained after priming. Track identity by priming extent.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_wnt8a import WntEightSignal, receptor, client, primed, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WntTwoSignal(WntEightSignal):
    source = (
        "PMID 12138115 rat Fzd9 activation by Wnt2. Extrapolate to "
        "human FZD9 in a permissive canonical complex. Assume LRP6 "
        "as coreceptor, one productive Wnt per Frizzled as in "
        "l06_wnt8a, unit encounter and priming scales, 2 T residence. "
        "GSK3B supplies the first phosphate using one ATP."
    )


fzd9, outside, bound = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_fzd9", "external_wnt2", "surface_wnt2_fzd9_lrp6",
))
parts: tuple[Component, ...] = (
    WntTwoSignal(ligand=outside, frizzled=fzd9, receptor=receptor, engaged=bound,
                 kinase=client, product=primed, atp=atp_c, adp=adp_c),
    Access(pool=fzd9).named("surface_fzd9_access"),
    synthesis(fzd9, 0 * U / T, source="Optional surface FZD9 input."),
    degradation(fzd9, 0.1 / T, source="Assume 10 T mean free receptor lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
