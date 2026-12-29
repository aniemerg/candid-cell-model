"""A dopamine-sulfating cohort competes with COMT and VMAT1.

Use only the dopamine interpretation of the VMAT1 pulse. Compare
granule delivery and cholesterol sulfation at equal cytosolic PAPS.
Count either dopamine sulfate as one dopamine and one transferred sulfate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_sult2b1 import pap, paps
from runs.contributions.l11_vmat1 import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DopamineSulfation(Component):
    source = (
        "P0DMN0 RHEA:67880 and MAR12001 RHEA:67885. PMID 15358107 duplicated human SULT1A3/4 "
        "loci. Borrow apparent Km values without inferring locus-specific "
        "activity or doubling expression. Human SULT1A3 PMID 17548063 "
        "3-O and 4-O apparent Km 2.59 and 2.21 micromolar, Vmax "
        "344 and 45.4 nmol per minute per mg. Normalize to combined "
        "capacity, using the same Dopamine scale as "
        "l07_comt scale 3.1 micromolar/U and PAPS 0.19 micromolar at "
        "PAPST1 scale 1 micromolar/U. Assume independent saturation, "
        "COMT-like 1/T turnover and buffered protons. Total PAP feeds BPNT1."
    )
    enzyme: Stock = reads_amount(U)
    dopamine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    minor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * donor / (0.19 * U + donor)
    transfer = cycle(rate=_capacity * (344 / 389.4) * dopamine / ((2.59 / 3.1) * U + dopamine),
                     per_cycle=[move(1, dopamine, sulfate), move(1, donor, spent)],
                     publish_extent=True)
    transfer_four = cycle(
        rate=_capacity * (45.4 / 389.4) * dopamine / ((2.21 / 3.1) * U + dopamine),
        per_cycle=[move(1, dopamine, minor), move(1, donor, spent)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_sult1a4", U)
sulfate = cell.stock(cytosol, "dopamine_3_o_sulfate", U)
minor = cell.stock(cytosol, "dopamine_4_o_sulfate", U)
reaction = DopamineSulfation(enzyme=active, dopamine=cargo, donor=paps, sulfate=sulfate, minor=minor, spent=pap)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional catecholamine context only."),
    degradation(active, 0.05 / T, source="Borrow SULT2B1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, sulfate: 0 * U, minor: 0 * U}
