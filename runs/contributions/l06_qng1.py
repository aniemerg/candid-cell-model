"""At matched QMP input vary QNG1 and follow TGT exchange and PRPS2.
One loss of QMP supplies one queuine and one pentose phosphate. Include
the queuine transferred to Q34 in the base balance. No tRNA decay inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_adprm import r5p
from runs.contributions.l06_queuine import queuine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class QueuosineSalvage(Component):
    source = (
        "R-HSA-9942295, PMID 36610787 human substrate-bound QNG1 "
        "and biochemical evidence support queuosine 5-monophosphate. "
        "Assume cytosolic access and buffered water, 1 U half response "
        "and 1/T turnover comparable to the illustrative TGT time scale."
    )
    enzyme: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    cleave = cycle(rate=turnover * enzyme * nucleotide / (1 * U + nucleotide),
                   per_cycle=[move(1, nucleotide, base), form(1, sugar)], publish_extent=True)


active = cell.stock(cytosol, "active_qng1", U)
qmp = cell.stock(cytosol, "queuosine_5_monophosphate", U)
# QNG1 (UniProt Q5T6V5, RHEA:75387) supplies the cytosol pool read by QueuosineSalvage.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "QNG1", active, 0.005 * U / T,
    source='Assume balanced 0.1 U matching TGT.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    QueuosineSalvage(enzyme=active, nucleotide=qmp, base=queuine, sugar=r5p),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow QTGAL 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U, qmp: 0 * U}
start.update(expression_birth.start)
