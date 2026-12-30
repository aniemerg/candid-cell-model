"""Methylate the carnosine made by CARNS1 with finite nucleocytosolic SAM.

Q8N4J0 RHEA:14205. PMID 26001783, recombinant human UPF0586, apparent
Km 4.959 mM for carnosine and 0.053 mM for SAM. Do not transfer rat
activity. For this comparison map 1 U concentration equivalent to
1 mM of either substrate in a fixed effective cytosolic volume.
This local scale sets the two half-responses only. Rapid donor exchange
as in l04_elp3. Buffer the proton. No protein methylation assigned.

Supply histidine and beta-alanine as for l11_carns1. Compare with and
without active cytosolic CARNMT1. Carnosine plus anserine counts the
beta-alanine ligated, excluding homocarnosine. Each anserine retains
one SAM methyl and leaves one SAH, reducing donor available to AMD1
and the shared histone writers. Terminal dipeptide over this pulse.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l11_carns1 import carnosine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class CarnosineMethylation(Component):
    source = (
        "PMID 26001783. Assume independent saturations and 1/T limiting "
        "turnover on the CARNS1 reference scale, with no product inhibition."
    )
    enzyme: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    transfer = cycle(
        rate=turnover * enzyme * (peptide / (4.959 * U + peptide)) * (donor / (0.053 * U + donor)),
        per_cycle=[move(1, peptide, product), move(1, donor, spent)], publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_carnmt1", U)
anserine = cell.stock(cytosol, "anserine", U)
# CARNMT1 forms a 2-chain enzyme. Mature CARNMT1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
carnmt1_assembly = homomer(
    "CARNMT1", cytosol, enzyme, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q8N4J0 (CARNMT1), RHEA:67076. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free CARNMT1 chains for the assembly route.
expression_birth = expression_sources.supply(
    "CARNMT1", carnmt1_assembly.chain, 0.1 * U / T,
    source='Assume replacement of 1 U cytosolic enzyme in 10 T.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    *expression_birth.parts,
    degradation(enzyme, 0.1 / T, source="Assume 10 T mean active lifetime."),
    CarnosineMethylation(enzyme=enzyme, peptide=carnosine, donor=sam, product=anserine, spent=sah),
)
start: dict[Stock, Quantity] = {enzyme: 1 * U, anserine: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *carnmt1_assembly.parts)
start.update(carnmt1_assembly.start)
