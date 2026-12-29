"""Q8WVK7 with PMID 17093495. Unpaired SKA2 is presented to the shared
proteasome, so SKA1 supply, not SKA2 supply, sets what the Ska complex
can reach.

PMID 17093495 (Hanisch, Silljé and Nigg, EMBO J 25:5504, human cells)
reports that SKA1 binds SKA2 and that SKA1 is required for SKA2
stability in vivo, and that depleting either subunit removes both from
kinetochores with a prolonged metaphase arrest. l01_ska2 already builds
the reversible SKA1:SKA2 precursor and says it omits free chain
turnover, so a supplied SKA2 pulse currently waits indefinitely for a
partner. Give the unpaired chain the loss the record reports.

Which contact protects: the protection here follows the direct
SKA1:SKA2 heterodimer contact, not shared kinetochore residence. Once
the chain has left free_ska2 it is no longer eligible, so the pair, the
primed trimer, the hexamer and the KMN-docked complex of l01_ska3 all
inherit protection from that first direct contact rather than from
membership of the later assemblies. The reciprocal claim, that SKA2 is
required for SKA1 stability, is not established by this record, so
free_ska1 is given no loss here: unknown, not zero.

What another route sees: presentation occupies a slot in the finite
free_proteasome_capacity of l09_turnover, so this competes with the
other clients of that pool, and the chain leaves as peptide
equivalents. Downstream, the hexamer and kinetochore occupancy that
l01_ska3, l01_ska1_pp1 and l12_ska_lattice read all fall when SKA1 is
scarce, however much SKA2 is supplied. Implemented here, not run.
"""
from cellmodel import Component, Quantity, Stock, U, parameter
from runs.contributions.l01_ska2 import second
from runs.contributions.l09_turnover import Capture, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UnpairedPresentation(Capture):
    source = (
        "Reuse the l09_turnover presentation proxy, whose exposure "
        "multiplier is switched off for the reference cohort by design, "
        "for a cohort that is genuinely exposed: an unassembled subunit "
        "whose partner surface is free. Measured: PMID 17093495 shows SKA1 "
        "is required for SKA2 stability in vivo, so the unpaired chain is "
        "short-lived in human cells. Assumed: exposure 1, the fully "
        "exposed end of this proxy's range, which with the pool's own "
        "0.5/(U T) encounter and 0.5 U of free capacity gives about "
        "0.25/T presentation of free SKA2, against 1/T pairing at 1 U free "
        "SKA1, so pairing wins at comparable supply and the loss only "
        "bites when SKA1 is scarce. It absorbs the unidentified ligase, "
        "the recognition step and any chaperone holding of the orphan "
        "chain, none of which this record resolves. Degradation is "
        "irreversible here and the slot is returned on completion, as for "
        "every other client of that pool."
    )
    eligibility = parameter(1, nonnegative=True)


bound = cell.stock(cytosol, "proteasome_ska2", U)
products = cell.stock(cytosol, "ska2_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    UnpairedPresentation(protein=second, free=free, bound=bound).named("l01b_unpaired_ska2_capture"),
    # The occupied slot holds one SKA2 equivalent, so the chain stays in
    # the SKA2 balance until it leaves as peptide equivalents. The queue
    # state carries no policy of its own, as for the ACTB queue it copies.
    Process(bound=bound, free=free, products=products).named("l01b_unpaired_ska2_process"),
)
# Compare primed hexamer and KMN-docked Ska at a matched SKA2 pulse with
# SKA1 supplied or withheld, and the free proteasome capacity left for
# the other clients.
start: dict[Stock, Quantity] = {bound: 0 * U, products: 0 * U}
