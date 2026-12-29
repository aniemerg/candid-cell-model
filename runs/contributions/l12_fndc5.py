"""FNDC5 Q8NAU1. PMC6298040 reports irisin binding to alphaVbeta5
and FAK phosphorylation in osteocyte-like cells. PMC10984146 supports
extracellular Hsp90alpha priming and a distinct binding footprint from
RGD ligands. Use soluble irisin only, in a primed surface cohort.
The extension to paxillin is an adhesion relay hypothesis (PMC4422366).
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_parva_pxn import pxn
from runs.contributions.l02_vtn_uptake import receptor, bound
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ptk6 import single, double
from runs.contributions.l12_met_pxn import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IrisinResponse(Component):
    source = (
        "Rapid equilibrium with a buffered extracellular ligand in excess. "
        "Assume equal access with or without vitronectin until coat capture. "
        "No receptor removal or RGD competition. Assume 1 U half scales "
        "for binding and local access of competent FAK/Src. Use l12_met_pxn "
        "per-site transfer at 1/T with unit ATP and kinase."
    )
    ligand: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    once: Stock = reads_amount(U)
    twice: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    affinity = parameter(1 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    _occupied = (available + engaged) * ligand / (affinity + ligand)
    _activity = transfer * kinase * atp * _occupied / (half + _occupied)
    first = cycle(rate=2 * _activity * plain,
                  per_cycle=[move(1, plain, once), move(1, atp, adp)])
    second = cycle(rate=_activity * once,
                   per_cycle=[move(1, once, twice), move(1, atp, adp)], publish_extent=True)


irisin = cell.stock(cytosol, "extracellular_irisin_boundary", U)
parts: tuple[Component, ...] = (
    IrisinResponse(ligand=irisin, available=receptor, engaged=bound, kinase=enzyme,
                   plain=pxn, once=single, twice=double, atp=atp_c, adp=adp_c),
)
# At equal ligand compare CRK engagement across coat capture rates.
# Each added mark exchanges one ATP for ADP. Receptor stays in l02.
start: dict[Stock, Quantity] = {irisin: 0 * U}
