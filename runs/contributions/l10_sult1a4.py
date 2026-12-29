"""A dopamine-sulfating cohort competes with COMT and VMAT1.

Use only the dopamine interpretation of the VMAT1 pulse. Compare
granule delivery and cholesterol sulfation at equal cytosolic PAPS.
Count dopamine 3-O-sulfate as one dopamine and one transferred sulfate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_sult2b1 import pap, paps
from runs.contributions.l11_vmat1 import cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DopamineSulfation(Component):
    source = (
        "P0DMN0 RHEA:67880. PMID 15358107 duplicated human SULT1A3/4 "
        "loci. Borrow apparent Km values without inferring locus-specific "
        "activity or doubling expression. Dopamine 8.3 micromolar at "
        "l07_comt scale 3.1 micromolar/U and PAPS 0.19 micromolar at "
        "PAPST1 scale 1 micromolar/U. Assume independent saturation, "
        "COMT-like 1/T turnover and buffered protons. Resolve 3-O only."
    )
    enzyme: Stock = reads_amount(U)
    dopamine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    sulfate: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme * donor / (0.19 * U + donor)
    transfer = cycle(rate=_capacity * dopamine / ((8.3 / 3.1) * U + dopamine),
                     per_cycle=[move(1, dopamine, sulfate), move(1, donor, spent)],
                     publish_extent=True)


active = cell.stock(cytosol, "active_sult1a4", U)
sulfate = cell.stock(cytosol, "dopamine_3_o_sulfate", U)
reaction = DopamineSulfation(enzyme=active, dopamine=cargo, donor=paps, sulfate=sulfate, spent=pap)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Optional catecholamine context only."),
    degradation(active, 0.05 / T, source="Borrow SULT2B1 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, sulfate: 0 * U}
