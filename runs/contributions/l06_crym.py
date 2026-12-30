"""At fixed Pyr2C vary P2C and follow EPRS1 charging and NADPH use.

Count P2C plus pipecolate and track Pyr2C conversion separately because
PAT1 can supply proline too. One reduced cofactor per product. No transfer
of mitochondrial P5C into either chemically distinct cytosolic cohort.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_pat1 import free as proline
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KetimineReduction(Component):
    source = (
        "Q14894 row 426485 (IDA), RHEA:12524 reverse. Human CRYM "
        "PMID 25931162 and UniProt kinetics at pH 7.2, 37 C support "
        "P2C and Pyr2C as substrates. Choose the NADPH branch. Assume "
        "unliganded competent sites, equal effective ketimine affinities "
        "and turnover, synthetic 0.5 U half scales and buffered protons. "
        "The two routes together cannot exceed the enzyme budget."
    )
    enzyme: Stock = reads_amount(U)
    p2c: Stock = reads_amount(U)
    pyr2c: Stock = reads_amount(U)
    pipecolate: Stock = reads_amount(U)
    proline: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * enzyme * donor / (donor + 0.5 * U) / (p2c + pyr2c + 0.5 * U)
    six = cycle(rate=_scale * p2c, per_cycle=[move(1, p2c, pipecolate), move(1, donor, spent)],
                publish_extent=True)
    five = cycle(rate=_scale * pyr2c, per_cycle=[move(1, pyr2c, proline), move(1, donor, spent)],
                 publish_extent=True)


active = cell.stock(cytosol, "active_crym_sites", U)
p2c = cell.stock(cytosol, "piperideine_2_carboxylate", U)
pyr2c = cell.stock(cytosol, "pyrroline_2_carboxylate", U)
pipecolate = cell.stock(cytosol, "l_pipecolate", U)
reaction = KetimineReduction(enzyme=active, p2c=p2c, pyr2c=pyr2c, pipecolate=pipecolate,
                             proline=proline, donor=nadph, spent=nadp)
# CRYM forms a 2-chain enzyme. Mature CRYM counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
crym_assembly = homomer(
    "CRYM", cytosol, active, ((1, 1, 2),),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.01 / T,
    source=("UniProtKB Q14894 (CRYM), RHEA:12524, PMID 17242435. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(crym_assembly.chain, 0.025 * U / T, source="Effective expression and assembly at initial balance."),
    degradation(active, 0.1 / T, source="Assume retirement slower than catalysis by a factor of ten."),
)
# Pulse either substrate explicitly at the shared cytosolic NADPH supply.
start: dict[Stock, Quantity] = {active: 0.25 * U, p2c: 0 * U, pyr2c: 0 * U, pipecolate: 0 * U}
parts = (*parts, *crym_assembly.parts)
start.update(crym_assembly.start)
