"""CIPC synthesis can remove free CLOCK-BMAL1 from E-box competition.

Q9C0C6 and PMID 17310242. Mammalian data support CIPC-CLOCK
association and CRY-independent inhibition. Select one available
nuclear CLOCK-BMAL1 pair per CIPC and no binding to occupied sites.
Loss of promoter access during capture is an effective approximation,
without assigning direct steric inhibition, any extra phosphorylation,
or a specific CIPC promoter. Supply mature transcript in a responsive
interval and assume rapid import. No estimate of circadian period.

At matched active dimers compare optional CIPC message with none
in a CRY-free pulse. Follow shared ribosome allocation, DEC1 and
PER messages. Held units retain one CIPC and both marked dimer chains.
Reversible release restores the same dimer. Count only unbound CIPC
for loss, with no change to the existing CLOCK production route.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import protein_turnover as pt
from runs.contributions import translation as tr
from runs.contributions.l07_clock import clock_bmal1
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CipcContact(NucleosomeContact):
    source = "PMID 17310242. Match ID2 effective clock contact at 1/(U T) and 2 T residence."


message, inactive, busy = (cell.stock(cytosol, "cipc_" + k, U) for k in ("mrna", "inactive", "ribosomes"))
chain = cell.stock(nucleus, "free_cipc", U)
held = cell.stock(nucleus, "cipc_clock_bmal1", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, busy, chain, held)}
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("cipc_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("translate_cipc"),
    pt.degradation(chain, 0.25 / T, source="Borrow DEC1 free 4 T lifetime."),
    RemodelerAccess(pool=chain).named("cipc_access"),
    CipcContact(reader=chain, free=clock_bmal1, bound=held),
)
