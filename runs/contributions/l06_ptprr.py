"""Cytosolic isoform pulse only. Follow ERK2 available for nuclear
entry and threonine-only intermediate available to DUSP6. Count one
phosphate retained on docking-deficient PTPRR over the short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp6 import active, single, phosphate_c
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PtprrGate(Component):
    source = (
        "Q15256 RHEA:10684. PMC1761141 PC12 assays support KIM-dependent "
        "ERK suppression by cytosolic PTPRR isoforms, with no corresponding "
        "effect for the transmembrane cohort. Transfer to human ERK2 "
        "conditionally. Assume PKA blockade of docking as for DUSP9 at "
        "0.25/(U² T), DUSP6 1 U midpoint and 0.5/T tyrosine turnover. "
        "Buffer water and omit threonine hydrolysis by PTPRR."
    )
    enzyme: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(0.25 / (U*U*T), nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    gate = cycle(rate=transfer * kinase * enzyme * atp,
                 per_cycle=[move(1, enzyme, blocked), move(1, atp, adp)])
    remove = cycle(rate=turnover * enzyme * dual / (1 * U + dual),
                   per_cycle=[move(1, dual, single), form(1, pi)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_soluble_ptprr", U)
blocked = cell.stock(cytosol, "ptprr_phospho_kim", U)
parts: tuple[Component, ...] = (
    Access(pool=enzyme).named("cytosolic_ptprr_access"),
    synthesis(enzyme, 0 * U/T, source="Optional soluble PTPRR supply."),
    degradation(enzyme, 0.1/T, source="Borrow DUSP6 lifetime of 10 T."),
    PtprrGate(enzyme=enzyme, blocked=blocked, kinase=pka, atp=atp_c, adp=adp_c,
              dual=active, single=single, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, blocked: 0 * U}
