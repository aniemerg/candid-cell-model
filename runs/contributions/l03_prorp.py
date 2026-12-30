"""O15091 PMID 18984158 and doi:10.1038/s41594-021-00637-y.
PRORP is the catalytic RNase P subunit recruited to TRMT10C and
SDR5C1. Track a finite pre-Lys tRNA cohort with the 3' processing
state already matched to the l03_trmt10c input. Follow cleavage
before methylation in this cohort without requiring universal order.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_trmt10c import paired, unmarked
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class LeaderRelease(Component):
    source = (
        "CPX-6155. Recruit one PRORP per assembled reader scaffold. "
        "Assume comparable 1 U recruitment scale for PRORP and equal "
        "1 U RNA midpoints for three clients. Preserve dilute "
        "slopes with a 1/T maximum per ternary enzyme. Buffer Mg and water. "
        "No SAM is consumed until the subsequent methylation."
    )
    reader: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    competitor1: Stock = reads_amount(U)
    competitor2: Stock = reads_amount(U)
    leader: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    affinity = parameter(1 * U, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    _complex = reader * nuclease / (affinity + reader + nuclease)
    cleave = cycle(
        rate=activity * _complex * precursor / (1 * U + precursor + competitor1 + competitor2),
        per_cycle=[spend(1, precursor), form(1, leader), form(1, trimmed)], publish_extent=True,
    )


# A light-strand pulse can delay release of 16S from RNA19.
# All three extents together are capped by active ternary enzyme.
primary = cell.stock(matrix, "light_transcript_glu_nd6", U)
rna19 = cell.stock(matrix, "rna19", U)
prorp = cell.stock(matrix, "active_prorp", U)
precursor = cell.stock(matrix, "mt_lys_with_5p_leader", U)
leader = cell.stock(matrix, "mt_lys_5p_leader", U)
route = LeaderRelease(reader=paired, nuclease=prorp,
                      competitor1=primary, competitor2=rna19,
                      precursor=precursor, leader=leader, trimmed=unmarked)
# PRORP (UniProt O15091, GO:0004526) supplies the matrix pool read by LeaderRelease.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Allow one further maturation
# delay after cleavage. Deliver one subunit per chain and leave partner requirements to the
# existing reaction.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "PRORP", prorp, 0.1 * U / T,
    source='Balance unit mature PRORP delivery.',
    route="matrix_folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(prorp, 0.1 / T, source="Borrow TRMT10C mean lifetime."),
)
# Vary PRORP with equal precursor. Leaders count newly delivered
# methylation substrates even if limited SAM restricts PUS1 input.
start: dict[Stock, Quantity] = {rna19: 0 * U, primary: 0 * U, prorp: 1 * U, precursor: 0 * U, leader: 0 * U}
start.update(expression_birth.start)
