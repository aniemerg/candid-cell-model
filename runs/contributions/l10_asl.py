"""Cytosolic arginine production shared by ARG1, RARS1 and CASTOR1.

P04424 GO:0004056 and GO:0005829. Human UniProt P04424 describes reversible
cleavage to arginine and fumarate. Count competent tetramer equivalents.
Assume free mixing without tissue-specific substrate channeling. Supply
free tRNA-Arg for a charging comparison. Net cleavage supplies identical
amounts of arginine and fumarate before downstream use.
"""

from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l06_arg1 import arginine
from runs.contributions.l12_impdh1 import fumarate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArgininosuccinateLyase(Component):
    source = (
        "Illustrative forward pulse. Assume cleavage on the ARG1 one T "
        "scale at unit enzyme and 10% reverse request at equal unit inputs. "
        "This ratio is a scenario assumption, not an equilibrium estimate."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    forward = parameter(1 / (U * T), nonnegative=True)
    reverse = parameter(0.1 / (U * U * T), nonnegative=True)
    cleave = cycle(
        rate=forward * active * substrate,
        per_cycle=[spend(1, substrate), form(1, amino), form(1, acid)],
        publish_extent=True,
    )
    condense = cycle(
        rate=reverse * active * amino * acid,
        per_cycle=[spend(1, amino), spend(1, acid), form(1, substrate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_asl_tetramer", U)
substrate = cell.stock(cytosol, "argininosuccinate", U)
reaction = ArgininosuccinateLyase(active=active, substrate=substrate, amino=arginine, acid=fumarate)
# ASL forms a 4-chain enzyme. Mature ASL counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
asl_assembly = homomer(
    "ASL", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=True, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB P04424 (ASL), RHEA:24020, PMID 11747433. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# One illustrative arginine-equivalent input as in l06_arg1.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(asl_assembly.chain, 4 * (0.1 * U / T), source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 1 * U}
parts = (*parts, *asl_assembly.parts)
start.update(asl_assembly.start)
