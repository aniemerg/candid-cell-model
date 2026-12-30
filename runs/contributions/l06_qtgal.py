"""Compare GALE reverse flux and Golgi donor import at matched Q34
Tyr tRNA input. Count one galactose per marked carrier and one UDP
returned. Use premodified Tyr tRNA separate from the His/Asn reporter.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_glycan import udp
from runs.contributions.l03_gale import galactose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class TyrQueuosineGalactosylation(Component):
    source = (
        "Human QTGAL Q67FW5 RHEA:78231, PMID 37992713 enzyme kinetics "
        "Km 73 nM Q34 tRNA-Tyr and 14 micromolar UDP-galactose. Assume "
        "1 U RNA = 1 micromolar as for TGT and 1 U donor = 10 micromolar "
        "in the accessible fraction. Independent saturation and 1/T "
        "turnover are illustrative. Exclude unmodified G34 acceptors."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    glycosylated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(rate=turnover * enzyme * acceptor / (0.073 * U + acceptor)
                     * donor / (1.4 * U + donor),
                     per_cycle=[move(1, acceptor, glycosylated), move(1, donor, spent)],
                     publish_extent=True)


active = cell.stock(cytosol, "active_qtgal", U)
acceptor = cell.stock(cytosol, "trna_tyr_q34", U)
marked = cell.stock(cytosol, "trna_tyr_galq34", U)
# QTGAL (UniProt Q67FW5, RHEA:78231) supplies the cytosol pool read by
# TyrQueuosineGalactosylation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "QTGAL", active, 0.005 * U / T,
    source='Assume delivery balancing 0.1 U as for TGT.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    TyrQueuosineGalactosylation(enzyme=active, acceptor=acceptor, glycosylated=marked,
                                donor=galactose, spent=udp),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Illustrative 20 T residence."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U, acceptor: 0 * U, marked: 0 * U}
start.update(expression_birth.start)
