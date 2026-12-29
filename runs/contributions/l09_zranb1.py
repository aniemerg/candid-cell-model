"""Q9UGI0. PMID 33380427 identifies HECTD1 stabilization by
TRABID and mixed K29/K48 autoubiquitination. Select a conditional
HECTD1 pulse already carrying a short K48 base. Assume one terminal
K29 addition crosses a disposal threshold. Retain the base after
editing, so free HECTD1 can re-enter the existing HSP90 reaction.
This topology and threshold are assumptions. Count one added Ub in
branched, occupied and committed products until recycling is resolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_hectd1 import active
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_uchl3 import Deconjugation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BranchAddition(Component):
    source = (
        "Assume intramolecular HECT relay from charged UBE2D, "
        "one transfer at 1/T at unit E2. Use the primed fraction "
        "only for matched K48-bearing input and supply. Existing "
        "first-order loss covers independent basal retirement."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    branched: Stock = reads_amount(U)
    primed = parameter(0, within=(0, 1))
    transfer = parameter(1 / (U * T), nonnegative=True)
    extend = cycle(rate=primed * transfer * ligase * donor,
                   per_cycle=[move(1, ligase, branched), move(1, donor, idle)], publish_extent=True)


class K29Editing(Deconjugation):
    source = (
        "PMID 25752573. Resolve terminal K29 hydrolysis alone. "
        "Borrow UCHL3 low-load cleavage coefficient as a time scale "
        "with water buffered. No K48 cleavage assigned to TRABID."
    )


enzyme, branched, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "active_trabid", "hectd1_k29_k48", "proteasome_hectd1", "hectd1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    BranchAddition(ligase=active, donor=charged, idle=e2, branched=branched),
    Access(pool=branched).named("hectd1_k29_access"),
    K29Editing(enzyme=enzyme, adduct=branched, peptide=active, free=ubiquitin),
    synthesis(enzyme, 0 * U / T, source="Optional cytosolic TRABID cohort."),
    degradation(enzyme, 0.1 / T, source="Borrow HECTD1 10 T lifetime."),
    Delivery(extracted=branched, available=free, occupied=busy).named("deliver_hectd1"),
    Process(bound=busy, free=free, products=products).named("process_hectd1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, branched, busy, products)}
