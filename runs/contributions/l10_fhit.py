"""Two adenylates return from one Ap3A, without phosphate release.

R03 P49789 GO:0047710 IDA 287948–50 and cytosol IDA 287964.
Compare equal Ap3A input with different active FHIT levels. ADP enters
competition between mitochondrial exchange, PGK1 and PKLR. Both released
adenylates affect gamma3 AMPK. Include two adenine units and three
phosphate units per remaining Ap3A in those balances.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_exchange import adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DinucleotideHydrolysis(Component):
    source = (
        "PMID 8794732, recombinant GST-Fhit, specificity constant for "
        "Ap3A 2.0e6 per M per s versus 6.7e3 for Ap4A. Retain only Ap3A "
        "and use the dilute substrate limit. Assume Mg available, water "
        "and protons buffered. Synthetic one T mean substrate residence "
        "at unit active enzyme, without absolute concentration mapping."
    )
    active: Stock = reads_amount(U)
    ap3a: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * active * ap3a,
        per_cycle=[spend(1, ap3a), form(1, adp), form(1, amp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_fhit", U)
ap3a = cell.stock(cytosol, "diadenosine_triphosphate", U)
reaction = DinucleotideHydrolysis(active=active, ap3a=ap3a, adp=adp_c, amp=amp)
# FHIT forms a 2-chain enzyme. Mature FHIT counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
fhit_assembly = homomer(
    "FHIT", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P49789 (FHIT), RHEA:13893. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(fhit_assembly.chain, 0.05 * U / T, source="Assume production balances loss at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime relative to 1 T substrate residence.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# Synthetic 0.05 U substrate pulse supplies at most 0.1 U adenylates.
start: dict[Stock, Quantity] = {active: 1 * U, ap3a: 0.05 * U}


# FHIT delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "FHIT", fhit_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *fhit_assembly.parts)
start.update(fhit_assembly.start)
