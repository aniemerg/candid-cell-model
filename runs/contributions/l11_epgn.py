"""Epithelial epigen shedding feeds the existing EGFR sorting route.

Compare EGF occupancy and Cbl substrate at matched EGFR and varying
surface ADAM17. Count one residual stub per released ligand, two
ligands per dimer and two per commitment. Stop ligand accounting at
commitment without extrapolating downstream signal duration.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_btc import BtcRelease, surface, receptor, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EpigenRelease(BtcRelease):
    source = (
        "Q6UW88 PMID 17169360 ADAM17-dependent epigen shedding. "
        "Freed et al. Cell 2017 S0092867417310668, EPGN stabilizes "
        "weaker EGFR dimers than EGF. Assume twice the EGF off rate "
        "for ligand and dimer, other rates as in BTC. Use 2:2 receptor "
        "complexes and assume compatible phosphotyrosine sorting. "
        "Water buffered and no mixed dimers."
    )


enzyme, precursor, stub, soluble, bound, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "surface_active_adam17", "surface_pro_epgn", "epgn_stub", "extracellular_epgn", "epgn_egfr", "epgn_egfr_pair"))
parts: tuple[Component, ...] = (
    Access(pool=bound).named("epgn_egfr_access"),
    Access(pool=pair).named("epgn_dimer_access"),
    EpigenRelease(protease=enzyme, precursor=precursor, stub=stub, soluble=soluble, target=surface,
                  bound=bound, pair=pair, marked=receptor, atp=atp_c, adp=adp_c, off=1 / T),
    synthesis(enzyme, 0 * U / T, source="Optional active surface ADAM17 delivery."),
    degradation(enzyme, 0.05 / T, source="Assume 20 T mean surface lifetime, slow versus shedding."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
