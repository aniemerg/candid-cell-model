"""Optional post-release endosomal iron pulse in a compatible cell.

Use a separate preloaded lumen pulse, excluding iron already delivered
by the lumped TFR route. Compare ferritin loading and mitochondrial
import with or without NADPH. Both lumen states and the labile stock
count two iron atoms per U. One NADPH reduces one pair.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l09_ferritin import iron
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class EndosomeReduction(Component):
    source = (
        "Q658P3 reverse RHEA:71767. PMID 26205815 human STEAP3 membrane "
        "assay with ferric NTA at 37 C and pH 7, apparent Km 5 micromolar "
        "ferric iron and 0.9 micromolar FAD. Assume active heme and FAD "
        "loaded sites. Choose illustrative 5 micromolar iron per 1 U pair "
        "pool for the saturation scale, ignoring chelation and pH shifts. "
        "Cytosolic NADPH feeds lumen-facing reduction. Use 1/T maximal "
        "turnover at unit NADPH and assume two DMT1 passages per pair "
        "over 1 T at unit transporter. Buffer protons and driving force."
    )
    enzyme: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    transporter: Stock = reads_amount(U)
    labile: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * donor * ferric / (ferric + 1 * U),
                   per_cycle=[move(1, ferric, ferrous), move(1, donor, oxidized)],
                   publish_extent=True)
    export = flow(source=ferrous, target=labile, rate=transfer * transporter * ferrous,
                  publish_total=True)


# Endosome-facing stocks indexed as for TFR2. Surface DMT1 stays separate.
enzyme = cell.stock(cytosol, "endosomal_holo_steap3", U)
transporter = cell.stock(cytosol, "endosomal_dmt1", U)
ferric = cell.stock(cytosol, "endosomal_ferric_pairs", U)
ferrous = cell.stock(cytosol, "endosomal_ferrous_pairs", U)
route = EndosomeReduction(enzyme=enzyme, ferric=ferric, ferrous=ferrous, donor=nadph,
                          oxidized=nadp, transporter=transporter, labile=iron)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(s, 0.05 * U / T, source="Assume delivery balanced at 1 U.") for s in (enzyme, transporter)),
    *(degradation(s, 0.05 / T, source="Borrow mitoferrin 20 T lifetime.") for s in (enzyme, transporter)),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, transporter: 1 * U, ferric: 0 * U, ferrous: 0 * U}
