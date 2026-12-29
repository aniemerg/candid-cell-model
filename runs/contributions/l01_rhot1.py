"""Q8IXI2. PMIDs 22396657, 24896179 and 27605430. Outer membrane
quality-control pulse. Compare RHOT1 survival, MFN2 tagging and shared
proteasome occupancy as mitochondrial USP30 varies. Count one RHOT1
chain through all states and products, i ubiquitins per tagged_i
until release. No simultaneous autophagic loss or peroxisomal mixing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_pdcd2 import EscortCommitment
from runs.contributions.l03_pink1_ub import parkin_p, charged, idle
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MiroEditing(Component):
    source = (
        "Use MFN2 unit transfer per UBE2L3 charge with rapid Parkin "
        "relay. Assume equal 1 T unit USP30 removal per terminal Ub "
        "and four tags for commitment as for PDCD2. Pool tag topology, "
        "buffer water and lump extraction into proteasome delivery."
    )
    ligase: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    editor: Stock = reads_amount(U)
    lower: Stock = reads_amount(U)
    higher: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * loaded * lower,
                per_cycle=[move(1, lower, higher), move(1, loaded, idle)])
    rescue = cycle(rate=cleavage * editor * higher,
                   per_cycle=[move(1, higher, lower), form(1, recycled)], publish_extent=True)


states = tuple(cell.stock(cytosol, f"outer_membrane_rhot1_ub_{i}", U) for i in range(5))
editor = cell.stock(cytosol, "mitochondrial_active_usp30", U)
busy = cell.stock(cytosol, "proteasome_rhot1", U)
products = cell.stock(cytosol, "rhot1_peptides", U)
parts: tuple[Component, ...] = (
    # One policy for untagged RHOT1. Parkin tagging here, kinesin loading in
    # l01b_kif5c_trak1 and TRAK2 binding in l12_trak2_rhot1 draw on it.
    Access(pool=states[0]).named("rhot1_access_0"),
    *(part for i in range(1, 5) for part in (
        Access(pool=states[i]).named(f"rhot1_access_{i}"),
        MiroEditing(ligase=parkin_p, loaded=charged, idle=idle, editor=editor,
                    lower=states[i-1], higher=states[i], recycled=ubiquitin).named(f"rhot1_edit_{i}"),
    )),
    EscortCommitment(tagged=states[4], slots=free, occupied=busy, recycled=ubiquitin).named("commit_rhot1"),
    Process(bound=busy, free=free, products=products).named("process_rhot1"),
    synthesis(editor, 0 * U / T, source="Optional mitochondrial USP30 supply."),
    degradation(editor, 0.1 / T, source="Borrow peroxisomal 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states + (editor, busy, products)}
