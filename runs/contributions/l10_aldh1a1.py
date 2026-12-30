"""MAR06646 RHEA:16178. Compare equal active-site amounts of
ALDH1A1 and ALDH1A2 at matched BCO1 retinal supply. Follow RAR
corepressor release and LDH redox input. Preserve a C20 retinoid
and convert one NAD+ to NADH for each aldehyde oxidized.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l10_aldh1a2 import RetinalOxidationA2
from runs.contributions.l10_aldh1a3 import acid
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinalOxidationA1(RetinalOxidationA2):
    source = (
        "P00352 PMC4306688 Table 2. Purified human ALDH1A1 apparent "
        "all-trans-retinal Km 285 nM at assumed 10 µM/U. Use matched "
        "A1:A2 catalytic rates 1.1:3.7 per minute to scale synthetic "
        "A2 maximum 1/T. Assume free aldehyde, inherited NAD+ midpoint "
        "0.048 U and buffered water and protons. Exclude cis substrates."
    )


class RetinalIsomers(Component):
    source = (
        "MAR06652 and MAR06675, PMID 9890568 human liver cytosolic ALDH1. "
        "Use finite cis pools on the cytosolic ER face, no luminal NAD "
        "exchange. Use measured Km ratios 5.5/2.2 for 9-cis/trans and "
        "4.6/2.2 for 13-cis/trans (micromolar apparent Km) with the "
        "PMC4306688 trans scale above and equal assumed turnover. Compare "
        "all-trans acid delivery at fixed BCO1 supply. Retain cis acids "
        "separately. Only oxidation supported here, acid reduction with "
        "NADH remains unsubstantiated."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    cis_acid: Stock = reads_amount(U)
    cis13: Stock = reads_amount(U)
    cis13_acid: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    turnover = parameter((1.1 / 3.7) / T, nonnegative=True)
    km = parameter(0.0285 * U, within=(0.0001, 1000))
    _a = aldehyde / km
    _b = cis / (2.5 * km)
    _c = cis13 / ((4.6 / 2.2) * km)
    _capacity = turnover * enzyme * nad / (0.048 * U + nad) / (1 + _a + _b + _c)
    oxidize = cycle(rate=_capacity * _a,
                    per_cycle=[move(1, aldehyde, acid), move(1, nad, nadh)], publish_extent=True)
    oxidize_cis = cycle(rate=_capacity * _b,
                        per_cycle=[move(1, cis, cis_acid), move(1, nad, nadh)], publish_extent=True)
    oxidize_cis13 = cycle(rate=_capacity * _c,
                          per_cycle=[move(1, cis13, cis13_acid), move(1, nad, nadh)], publish_extent=True)


active = cell.stock(cytosol, "active_aldh1a1", U)
cis = cell.stock(cytosol, "9_cis_retinal", U)
cis_acid = cell.stock(cytosol, "9_cis_retinoate", U)
cis13 = cell.stock(cytosol, "13_cis_retinal", U)
cis13_acid = cell.stock(cytosol, "13_cis_retinoate", U)
route = RetinalIsomers(enzyme=active, aldehyde=retinal, acid=acid, nad=nad, nadh=nadh,
                       cis=cis, cis_acid=cis_acid, cis13=cis13, cis13_acid=cis13_acid)
# ALDH1A1 forms a 4-chain enzyme. Mature ALDH1A1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
aldh1a1_assembly = homomer(
    "ALDH1A1", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P00352 (ALDH1A1), RHEA:16185, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(aldh1a1_assembly.chain, 0 * U / T, source="Conditional ALDH1A1 expression pulse only."),
    degradation(active, 0.05 / T, source="Match ALDH1A2 illustrative 20 T residence."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, cis, cis_acid, cis13, cis13_acid)}
parts = (*parts, *aldh1a1_assembly.parts)
start.update(aldh1a1_assembly.start)
