"""Nuclear SF-1-bound lipid, distinct from membrane PIP2 pools.

Q8NFU5 556190/193 IEA. PMID 22715467 supports IPMK phosphorylation
of PIP2 while bound to SF-1. PMC4210282 reports enhanced coactivator
recruitment. Follow one ligand per receptor through a pulse with no
lipid exchange. Assume rapid ATP exchange as in l07_npbaf.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class ReceptorLipid(Component):
    source = (
        "Allow IPMK access only before coactivator docking. Assume 1/T "
        "conversion at unit ATP and kinase, equal association rates and "
        "twofold longer coactivator residence with PIP3. The fold change "
        "is hypothetical. No downstream transcription specificity assumed."
    )
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    tris: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    low: Stock = reads_amount(U)
    high: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off2 = parameter(1 / T, nonnegative=True)
    off3 = parameter(0.5 / T, nonnegative=True)
    modify = cycle(rate=activity * enzyme * atp * bis,
                   per_cycle=[move(1, atp, adp), move(1, bis, tris)], publish_extent=True)
    bind2 = cycle(rate=binding * free * bis,
                  per_cycle=[spend(1, free), spend(1, bis), form(1, low)])
    bind3 = cycle(rate=binding * free * tris,
                  per_cycle=[spend(1, free), spend(1, tris), form(1, high)])
    leave2 = cycle(rate=off2 * low, per_cycle=[spend(1, low), form(1, free), form(1, bis)])
    leave3 = cycle(rate=off3 * high, per_cycle=[spend(1, high), form(1, free), form(1, tris)])


enzyme, bis, tris, free, low, high = (
    cell.stock(nucleus, name, U) for name in
    ("active_ipmk", "sf1_pip2", "sf1_pip3", "sf1_coactivator", "sf1_pip2_bound", "sf1_pip3_bound")
)
route = ReceptorLipid(enzyme=enzyme, atp=atp_c, adp=adp_c, bis=bis, tris=tris,
                      free=free, low=low, high=high)
supply = synthesis(enzyme, 0.1 * U / T, source="Effective nuclear delivery balanced at 1 U.")
loss = degradation(enzyme, 0.1 / T, source="Synthetic mean lifetime 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
# Unit coactivator capacity awaits a receptor pulse.
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, free: 1 * U, bis: 0 * U, tris: 0 * U, low: 0 * U, high: 0 * U,
}
