"""P35609. Cardiac alpha-actinin supply competes with SCF-FBXL22.

PMID 22972877 supports FBXL22 binding to SKP1 and CUL1 and proteasome
turnover of alpha-actinin. Select free ACTN2 before pairing as the
accessible fraction. Do not assign the E3 a dimer-splitting reaction.
Replace each preassembled l12_actn2 input by two available chains and
vary FBXL22 to compare NRAP contacts, titin anchoring and PIP2 use.
Hepatocyte total copies cannot calibrate a cardiac precursor pool.

Count each dimer and its descendants twice. Bound, tagged, busy and
peptide states each count once toward ACTN2. Bound retains one SCF
and each commitment consumes one charged package. Tag recycling
is outside the shared proteasome service.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_btrc import ScfAssembly, core, donor, PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_actn2 import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ActininPair(Component):
    source = "Assume stable ACTN2 pairing with half depletion in 1 T at unit initial chain supply."
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    pair = cycle(rate=capture * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)])


class ActininTag(PerRecognition):
    source = (
        "Borrow SCF unit encounter, 2 T residence and transfer in "
        "1 T at unit donor without requiring PER1-like phosphorylation."
    )


chain, receptor, active, held, tagged, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_actn2_chain", "free_fbxl22", "active_scf_fbxl22", "scf_fbxl22_actn2",
        "tagged_actn2", "proteasome_actn2", "actn2_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    ActininPair(chain=chain, dimer=dimer),
    ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_fbxl22"),
    ActininTag(ligase=active, client=chain, bound=held, package=donor, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_actn2"),
    Process(bound=busy, free=free, products=products).named("process_actn2"),
    Access(pool=chain).named("actn2_pairing_access"),
    Access(pool=active).named("fbxl22_active_access"),
    Access(pool=held).named("fbxl22_actn2_access"),
    synthesis(receptor, 0 * U / T, source="Optional cardiac FBXL22 pulse."),
    degradation(active, 0.1 / T, source="Match 10 T idle SCF lifetime as for FBXL19."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
