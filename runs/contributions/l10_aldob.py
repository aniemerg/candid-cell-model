"""Cytosolic ALDOB with competing fructose substrates.

P05062 GO:0004332 and GO:0061609, human UniProt P05062 catalytic activity
(PMID 10970798). Only the bisphosphate route creates phosphorylated
glyceraldehyde. Each yields one DHAP per hexose. Allow reversible F1P cleavage
via l10_aldob_return and reversible tagatose 1-P cleavage here. ALDOA coexpression is
illustrative. l10_fbp2 supplies the shared bisphosphate allocation.
"""

from runs.contributions.l09_turnover import shared_draws
from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l10_fbp2 import fbp, dhap, gap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AldolaseB(Component):
    source = (
        "MAR01038 adds the C4 epimer tagatose 1-P. Borrow weaker "
        "binding from Vincent et al. 1989 hepatocyte work summarized "
        "in the UK ACNFP tagatose dossier p53. Assume fivefold higher "
        "Km and rare reverse condensation (1% of l10_aldob_return "
        "at unit inputs). The optional pulse and fructose 1-P share "
        "the same C3 ketone phosphate and free D-glyceraldehyde. "
        "Use a common competitive denominator. Assume equivalent turnover "
        "of 1/T and half saturation at 1 U for each donor in isolation, "
        "matching the ALDOA reference request at 1 U bisphosphate."
    )
    active: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    epimer: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km_mono = parameter(1 * U, within=(0.001, 1000))
    km_bis = parameter(1 * U, within=(0.001, 1000))
    km_tag = parameter(5 * U, within=(0.001, 1000))
    back = parameter(0.01 / (U * U * T), nonnegative=True)
    _load = 1 + mono / km_mono + bis / km_bis + epimer / km_tag
    release = cycle(
        rate=turnover * active * epimer / km_tag / _load,
        per_cycle=[spend(1, epimer), form(1, ketone), form(1, aldehyde)], publish_extent=True,
    )
    rejoin = cycle(
        rate=back * active * ketone * aldehyde / _load,
        per_cycle=[spend(1, ketone), spend(1, aldehyde), form(1, epimer)], publish_extent=True,
    )
    glycolysis = cycle(
        rate=turnover * active * bis / km_bis / _load,
        per_cycle=[spend(1, bis), form(1, ketone), form(1, phosphorylated)],
        publish_extent=True,
    )
    fructolysis = cycle(
        rate=turnover * active * mono / km_mono / _load,
        per_cycle=[spend(1, mono), form(1, ketone), form(1, aldehyde)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_aldob", U)
f1p = cell.stock(cytosol, "fructose_1_phosphate", U)
glyceraldehyde = cell.stock(cytosol, "glyceraldehyde", U)
tag1p = cell.stock(cytosol, "d_tagatose_1_phosphate", U)
reaction = AldolaseB(active=active, mono=f1p, epimer=tag1p, bis=fbp, ketone=dhap,
                     aldehyde=glyceraldehyde, phosphorylated=gap)
# ALDOB forms a 4-chain enzyme. Mature ALDOB counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
aldob_assembly = homomer(
    "ALDOB", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P05062 (ALDOB), RHEA:14729. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Start without a fructose pulse or its aldehyde product.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(aldob_assembly.chain, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, f1p: 0 * U, tag1p: 0 * U, glyceraldehyde: 0 * U}
parts = (*parts, *aldob_assembly.parts)
start.update(aldob_assembly.start)

parts = (*parts, *shared_draws(f1p))
