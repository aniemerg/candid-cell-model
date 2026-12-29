"""R-HSA-9618392, PMID 22673513. Extend the reported ARL7
(ARL4C) repression to an optional LXR-responsive human cohort.
Assume stable RNA, one inhibitory site per transcript and normal
completion of prior starts. Compare ARL4C message pulses at fixed
miR-26a for ABCA1 occupancy and shared ribosome demand. Each held
message reserves one loaded AGO2 and one TNRC6C. Keep nascent
protein separate from nucleotide loading or membrane targeting.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_vapa as family, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


message, bound, engaged, protein = (
    cell.stock(cytosol, key, U) for key in
    ("arl4c_message", "arl4c_mir26a", "arl4c_engaged", "new_arl4c")
)
parts: tuple[Component, ...] = (
    # Match PTEN and ABCA1 unit-input capture and residence of 1 T.
    family.FamilyCapture(loaded=family.loaded26, effector=family.scaffold,
                         template=message, bound=bound).named("arl4c_mir26a_capture"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=protein).named("translate_arl4c"),
    degradation(protein, 0.05 / T, source="Assume 20 T lifetime as for ABCA1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, bound, engaged, protein)}
