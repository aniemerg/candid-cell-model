"""A distinct NAD-capped RNA pulse feeds the existing NMNAT1 step.

Compare 1 U supplied capped RNA with and without deNADding. Count the
RNA backbone separately from the NMN moiety. One NMN can support one
new oxidized NAD through ATP-dependent adenylylation. Cleaving the cap
does not directly oxidize, reduce or consume free NAD(H).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.bridge_supply import assemble_supply
from runs.contributions.l12_nampt import nmn
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RNADeNADding(Component):
    source = (
        "Q9BQG2 rows 647280 (EXP) and 647299 (cytoplasm IDA). "
        "PMC6527130, mammalian structures and human cell data support "
        "diphosphate cleavage leaving 5-prime monophosphorylated RNA. "
        "Assume available catalytic metal and water, and net delivery "
        "of released NMN to nuclear salvage during the pulse. Choose "
        "1 T fractional timescales at 1 U enzyme like nicotinamide "
        "exchange. Peroxisomal dinucleotide hydrolysis is separate."
    )
    active: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    decapped: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    cleave = cycle(
        rate=activity * active * capped,
        per_cycle=[spend(1, capped), form(1, decapped), form(1, released)],
        publish_extent=True,
    )
    transfer = flow(source=released, target=nuclear, rate=delivery * released, publish_total=True)


active = cell.stock(cytosol, "active_nudt12", U)
capped = cell.stock(cytosol, "nad_capped_rna", U)
decapped = cell.stock(cytosol, "nudt12_monophosphate_rna", U)
released = cell.stock(cytosol, "nmn", U)
route = RNADeNADding(active=active, capped=capped, decapped=decapped, released=released, nuclear=nmn)
supply = synthesis(active, 0.05 * U / T, source="Assume steady cytoplasmic supply at 1 U.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative NNMT lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, capped: 0 * U, decapped: 0 * U, released: 0 * U}


# Human NUDT12, UniProtKB 2026_04 Q9BQG2. Release one free cytosolic chain per translation
# completion.
# UniProtKB Q9BQG2, RHEA:60876, reviewed subunit annotation, PMID 31875550.
# Count 2 mature chain equivalents per completed particle. The original mature start is
# preassembled. Steps, rates and the relative yield are assumed.
nudt12_assembly, expression_birth = assemble_supply(
    parts, "NUDT12", active, cytosol, ((1, 1, 2),),
    route="rapid", existing_message=True, shared=False,
    association=1 / (U * T), dissociation=0.05 / T,
    occupancy=0 / U, loss=0.025 / T,
    source="NUDT12 precursor loss is illustrative. UniProtKB Q9BQG2 supports the assembly.",
)
parts = expression_birth.parts
start.update(expression_birth.start)
