"""Q08623 381261 (IDA), 381262 (cytosol). Human HDHD1/PUDP,
PMID 20722631 and UniProt Q08623 kinetics: Km 0.38 micromolar for
free 5'-PsiMP vs 1.5 millimolar for 3'-AMP. Resolve only the former
with Mg and water buffered. Use an assumed local 100 micromolar/U
as for HPGD. An RNA breakdown pulse supplies the free nucleotide.
No direct hydrolysis of modified intact tRNA or inferred nucleoside
salvage. The released phosphate joins PNP and GAPDH substrate supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PseudouridineHydrolysis(Component):
    source = (
        "Q08623 GO:1990738. Set maximal clearance equal to one Km-sized "
        "pulse per T at unit active enzyme. Both products count one per event."
    )
    enzyme: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    km = parameter(0.0038 * U, within=(0.000001, 1000))
    turnover = parameter(0.0038 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * nucleotide / (nucleotide + km),
                      per_cycle=[spend(1, nucleotide), form(1, nucleoside), form(1, phosphate)],
                      publish_extent=True)


active = cell.stock(cytosol, "active_pudp", U)
psimp = cell.stock(cytosol, "pseudouridine_5_monophosphate", U)
psi = cell.stock(cytosol, "pseudouridine", U)
reaction = PseudouridineHydrolysis(enzyme=active, nucleotide=psimp, nucleoside=psi, phosphate=phosphate_c)
supply = synthesis(active, 0.05 * U / T, source="Assume steady competent protein delivery.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative HPGD 20 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, psimp: 0.0038 * U, psi: 0 * U}


# PUDP (UniProt Q08623, RHEA:10944) supplies the cytosol pool read by
# PseudouridineHydrolysis.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "PUDP", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
