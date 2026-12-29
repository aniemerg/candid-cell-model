"""R-HSA-1605535. PMID 20661474 mouse myocyte and hepatocyte
promoter response to PGC-1alpha through ERRalpha. Extrapolate only
with accessible response sites. PMID 12374852 human mitochondrial
processing activates SIRT3. Use matrix MPP before ACSS1 and SOD2.
"""

from cellmodel import Component, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l03_esrra import ErrInduction, receptor
from runs.contributions.l03_mpp_beta import BetaProcessing, mpp
from runs.contributions.l03_sirt3 import sirt
from runs.contributions.l10_pgc1a import product
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell, nucleus


class SirtInduction(ErrInduction):
    source = (
        "Borrow ESRRA induced expression scales. Assume one T "
        "matrix precursor transit, sufficient transport capacity."
    )


class BasalMessage(Component):
    source = "Assume basal SIRT3 transcription independent of ERRalpha." 
    transcript: Stock = reads_amount(U)
    basal = parameter(0.025 * U / T, nonnegative=True)
    constitutive = flow(source=external("implicit_nucleotides"), target=transcript,
                        rate=basal, publish_total=True)


locus = cell.stock(nucleus, "sirt3_response_sites", U)
bound = cell.stock(nucleus, "sirt3_erralpha_pgc1a", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "sirt3_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
incoming, occupied, leader = (
    cell.stock(matrix, name, U) for name in ("imported_pre_sirt3", "mpp_pre_sirt3", "released_sirt3_leader")
)
# At 0.25/T message loss, 0.025 U/T basal transcription supports
# 0.1 U mRNA and the old 0.1 U/T supply at one free ribosome U.
# Start empty to expose startup delay and competing demands.
parts: tuple[Component, ...] = (
    SirtInduction(factor=receptor, coactivator=product, locus=locus, bound=bound,
                  message=message, precursor=precursor, imported=incoming),
    BasalMessage(transcript=message),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_sirt3"),
    tr.MessageDecay(message=message, inactive=inactive).named("sirt3_decay"),
    BetaProcessing(enzyme=mpp, precursor=incoming, occupied=occupied, mature=sirt,
                   leader=leader).named("mpp_sirt3"),
)
# Each leader counts one new active enzyme before existing loss.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, message, inactive, engaged, precursor, incoming, occupied, leader)
}
