"""Q969P5 on P15172. Give the assembled SCF-atrogin-1 of l09_fbxo32 its
second documented client: MyoD1, which it ubiquitinates for proteasomal
degradation.

The step. PMID 15531760 (Tintignac et al. 2005, J Biol Chem; myogenic
cells, in vitro ubiquitylation and overexpression) reports that
SCF(MAFbx), the FBXO32 ligase, ubiquitinates MyoD and targets it for
degradation, with the MyoD basic helix-loop-helix region required for
recognition, and that raising MAFbx lowers MyoD protein. That is the
negative effect in the record, and it is a ligase acting on a substrate
rather than a signed edge: the same reaction the cell already runs for
calcineurin A in l09_fbxo32, on the client that record is actually
about.

What changes for a downstream partner. free_myod1 is the monomer pool
that l12_myod1 pairs with TCF12 beta into the competent dimer, which
l07_myog and l05_mir206 read at the MYOG promoter and for pri-miR-206,
and which l01_six4 and l01_mef2c_myog read as the partner in their
cooperative occupancies. Every MyoD1 tagged here is one fewer for that
dimer, so transcript supply at both loci falls. Two shared quantities
also move: the charged donor packages of l09_fem1a and the finite
free_proteasome_capacity of l09_turnover, for which MyoD1 now competes
with calcineurin A and the other clients.

Reused unchanged: the atrogin transfer, delivery and processing
components and their rates, the assembled scf_fbxo32 pool, which is read
and retained, and the monomer allocation that l12_myod1 owns, so the
pairing, the 10 T unpaired loss it already applies and this route share
that pool. Added: only the three states this client passes through.

Compartments. free_myod1 is nuclear while the ligase, the donor and the
proteasome capacity are cytosolic in this cell, which does not resolve a
separate nuclear ubiquitin-proteasome pool. MAFbx is reported in
myotube nuclei, so the tagged state is kept nuclear and nuclear export
is lumped into the delivery step, whose own terms already assume an
extracted client is eligible. Replaceable once a nuclear pool exists.
Implemented here, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fbxo32 import AtroginTransfer, ligase
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Process, free
from runs.contributions.l12_myod1 import chain
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus

# One MyoD1 and one donor package per tagged unit, one MyoD1 equivalent
# per occupied slot and per peptide equivalent, so the chain stays in the
# MyoD1 balance until it leaves as peptides. No chain length or
# recognition site is assigned: PMID 15531760 locates recognition in the
# basic helix-loop-helix region but gives no stoichiometry or rate.
tagged = cell.stock(nucleus, "ubiquitinated_myod1", U)
occupied = cell.stock(cytosol, "proteasome_myod1", U)
products = cell.stock(cytosol, "myod1_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    AtroginTransfer(ligase=ligase, donor=donor, client=chain,
                    tagged=tagged).named("l01b_tag_myod1"),
    Delivery(extracted=tagged, available=free, occupied=occupied).named("l01b_deliver_myod1"),
    Process(bound=occupied, free=free, products=products).named("l01b_process_myod1"),
)
# Compare the competent MyoD dimer, MYOG message and pri-miR-206 at a
# matched MyoD1 and TCF12 beta pulse with atrogin supplied or withheld,
# and the calcineurin A route and free proteasome capacity beside them.
start: dict[Stock, Quantity] = {tagged: 0 * U, occupied: 0 * U, products: 0 * U}
