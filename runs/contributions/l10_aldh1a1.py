"""MAR06646 RHEA:16178. Compare equal active-site amounts of
ALDH1A1 and ALDH1A2 at matched BCO1 retinal supply. Follow RAR
corepressor release and LDH redox input. Preserve a C20 retinoid
and convert one NAD+ to NADH for each aldehyde oxidized.
"""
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
        "MAR06652, PMID 9890568 human liver cytosolic ALDH1. Assume a "
        "finite 9-cis pool available on the cytosolic ER face, no luminal "
        "NAD exchange. Use measured cis/trans Km ratio 5.5/2.2 with the "
        "PMC4306688 trans scale above and equal assumed turnover. Compare "
        "all-trans acid delivery at fixed BCO1 supply. Retain 9-cis acid "
        "separately. Only oxidation supported here, acid reduction with "
        "NADH remains unsubstantiated."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    cis_acid: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    turnover = parameter((1.1 / 3.7) / T, nonnegative=True)
    km = parameter(0.0285 * U, within=(0.0001, 1000))
    _a = aldehyde / km
    _b = cis / (2.5 * km)
    _capacity = turnover * enzyme * nad / (0.048 * U + nad) / (1 + _a + _b)
    oxidize = cycle(rate=_capacity * _a,
                    per_cycle=[move(1, aldehyde, acid), move(1, nad, nadh)], publish_extent=True)
    oxidize_cis = cycle(rate=_capacity * _b,
                        per_cycle=[move(1, cis, cis_acid), move(1, nad, nadh)], publish_extent=True)


active = cell.stock(cytosol, "active_aldh1a1", U)
cis = cell.stock(cytosol, "9_cis_retinal", U)
cis_acid = cell.stock(cytosol, "9_cis_retinoate", U)
route = RetinalIsomers(enzyme=active, aldehyde=retinal, acid=acid, nad=nad, nadh=nadh,
                       cis=cis, cis_acid=cis_acid)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Conditional ALDH1A1 expression pulse only."),
    degradation(active, 0.05 / T, source="Match ALDH1A2 illustrative 20 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, cis: 0 * U, cis_acid: 0 * U}
