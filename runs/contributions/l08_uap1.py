"""Q16222 row 445173, PMID 9765219. Recombinant human AGX isoform
comparison motivates using AGX2 for GlcNAc-1-P. RHEA:13509 gives the
pairing of UTP and sugar phosphate with UDP-GlcNAc and diphosphate.

Use only the UTP reserved by the glycan recharge step. With lipid and
GlcNAc-6-P pulses, PGM3 can now support repeated ALG13/14 transfer.
Each reuse moves one uridine from UTP into donor. One additional
sugar enters that donor per PPi released. Other sugar donors omitted.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_glycan import donor, utp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l06_amdhd2 import glcnac1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlcNAcActivation(Component):
    source = (
        "Assume Mg available, low substrate amounts and negligible reverse "
        "flux during donor use at low PPi. Borrow glycan recharge scale "
        "of 1 U/T for 1 U each of enzyme and substrates."
    )
    enzyme: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    diphosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    activate = cycle(
        rate=activity * enzyme * nucleotide * sugar,
        per_cycle=[move(1, nucleotide, activated), spend(1, sugar), form(1, diphosphate)],
        publish_extent=True,
    )


agx2 = cell.stock(cytosol, "active_uap1_agx2", U)
reaction = GlcNAcActivation(enzyme=agx2, nucleotide=utp, sugar=glcnac1,
                            activated=donor, diphosphate=ppi)
supply = synthesis(agx2, 0.1 * U / T, source="Assume 1 U steady active amount.")
loss = degradation(agx2, 0.1 / T, source="Borrow PGM3 illustrative 10 T mean lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {agx2: 1 * U}
