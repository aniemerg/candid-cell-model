"""Divert cytosolic dopamine before VMAT1 and granule DBH.

P21964. PMID 11559542's 74 and 108 µM values at 37 C are for
2-hydroxyestrone and 2-hydroxyestradiol. Use the actual catecholamine
of the l07_dbh comparison instead. PMID 7082642 (human brain membrane
COMT) reports dopamine Km 3.3 µM, SAM Km 3.1 µM and SAM-first
binding. Borrow those values for an optional cytosol-facing membrane
cohort with a local 1 U = 3.1 µM scale for both metabolites. This is
an extrapolation to the chromaffin setting. Buffer Mg and protons.

Compare equal dopamine pulses with or without enzyme. Count free,
stored, DBH-converted and 3-methoxytyramine forms. Limit products
to the meta branch. Rapid SAM exchange follows l04_elp3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l11_vmat1 import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MembraneCOMT(Component):
    source = (
        "PMID 7082642. Ordered initial-rate denominator assuming SAM "
        "dissociation constant equals its Km. Ignore product inhibition "
        "and assume 1/T turnover at saturation."
    )
    enzyme: Stock = reads_amount(U)
    dopamine: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _kd = (3.3 / 3.1) * U
    _denominator = (1 * U + donor) * _kd + (1 * U + donor) * dopamine
    methylate = cycle(
        rate=turnover * enzyme * donor * dopamine / _denominator,
        per_cycle=[move(1, dopamine, product), move(1, donor, spent)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_membrane_comt", U)
product = cell.stock(cytosol, "meta_methoxytyramine", U)
start: dict[Stock, Quantity] = {enzyme: 0 * U, product: 0 * U}
parts: tuple[Component, ...] = (
    synthesis(enzyme, 0 * U / T, source="Optional membrane cohort, 0.1 U/T sustains 1 U."),
    degradation(enzyme, 0.1 / T, source="Assume VMAT1-like 10 T lifetime."),
    RemodelerAccess(pool=cargo).named("cytosolic_catecholamine_access"),
    MembraneCOMT(enzyme=enzyme, dopamine=cargo, product=product, donor=sam, spent=sah),
)

parts = (*parts, *shared_draws(product))
