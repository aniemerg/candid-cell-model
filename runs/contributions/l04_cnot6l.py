"""Q96LI5 and human CCR4-NOT reconstitution doi:10.1038/s41467-019-11094-z.
Use CCR4b in place of reconstituted CCR4a, with assumed equivalent
CAF1 docking. Only free CNOT6L templates initiate. Count a single
CNOT6L per occupied CNOT1:CAF1 module and keep the nuclease through
repeated turnovers. Translation supplies it and free protein retires.

At matched miR-106 and accessible CNOT1 vary CNOT6L RNA. Follow
available ribosomes and delayed VAPA shortening. Apply the existing
TNRC6C tail model to both guide-bound transcripts as a conditional
extension of reversible occupancy. Count inactive VAPA separately and
one guide complex released per 68 AMP. No direct slicing.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_cnot1 as module, l06_vapa as vapa, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Ccr4bShortening(module.GuidedShortening):
    source = "Assume equal access and 1/(U T) shortening as for CAF1 alone."


busy, enzyme, complete, inactive = (
    cell.stock(cytosol, name, U) for name in
    ("cnot6l_ribosomes", "free_cnot6l", "cnot1_cnot7_cnot6l", "vapa_short_tail")
)
parts: tuple[Component, ...] = (
    tr.Translation(message=module.target.message, free=tr.free, engaged=busy,
                   product=enzyme).named("cnot6l_translation"),
    degradation(enzyme, 0.1 / T, source="Assume free CAF1-like 10 T lifetime."),
    module.CapPartner(cap=module.assembled, partner=enzyme, occupied=complete).named("ccr4b_capture"),
    Access(pool=module.assembled).named("caf1_scaffold_access"),
    Access(pool=enzyme).named("free_ccr4b_access"),
    Access(pool=vapa.bound).named("vapa_mir106_access"),
    Ccr4bShortening(enzyme=complete, occupied=vapa.bound, inactive=inactive,
                    ready=vapa.ready, amp=module.caf.amp).named("vapa_shortening"),
    Ccr4bShortening(enzyme=complete, occupied=module.target.held, inactive=module.target.inactive,
                    ready=vapa.ready, amp=module.caf.amp).named("cnot6l_shortening"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (busy, enzyme, complete, inactive)}
