"""Compare FASN palmitate synthesis and BPNT1 turnover as Mg varies.
One CoA produces one PAP per arm. Count one installed arm per intermediate
and two per newly completed dimer, including losses after maturation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l02_fasn import apo, active as holo
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l12_bpnt1 import pap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class AcpMaturation(Component):
    source = (
        "RHEA:12068, UniProt Q9NRN7 and PMID 18022563 human PPT with "
        "ACP, CoA and Mg. Borrow apparent Km 0.025 mM CoA and 0.44 mM "
        "Mg from isolated enzyme. Assume 1 U corresponds locally to "
        "0.025 mM CoA or 0.25 mM Mg. Mg retained. Assume separable "
        "saturation and 1/T turnover, 1 U half response for available "
        "arms. Count only doubly modified dimers as fully active."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    magnesium: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = (turnover * enzyme * donor / (1 * U + donor)
                 * magnesium / (1.76 * U + magnesium) / (1 * U + 2 * bare + single))
    first = cycle(rate=_capacity * 2 * bare,
                  per_cycle=[move(1, donor, spent), move(1, bare, single)], publish_extent=True)
    second = cycle(rate=_capacity * single,
                   per_cycle=[move(1, donor, spent), move(1, single, complete)], publish_extent=True)


enzyme = cell.stock(cytosol, "active_aasdhppt", U)
single = cell.stock(cytosol, "single_holo_fasn_dimer", U)
# AASDHPPT (UniProt Q9NRN7, RHEA:12068) supplies the cytosol pool read by AcpMaturation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "AASDHPPT", enzyme, 0.05 * U / T,
    source='Assume balanced supply at 1 U active PPT.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    AcpMaturation(enzyme=enzyme, donor=coa, spent=pap, magnesium=mg_in,
                  bare=apo, single=single, complete=holo),
    *expression_birth.parts,
    degradation(enzyme, 0.05 / T, source="Borrow illustrative FASN 20 T lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, single: 0 * U}
start.update(expression_birth.start)
