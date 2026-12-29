"""Compare local dwell and DNM3 cycling at matched GluA2 and
glutamate across SynDIG1 pulses. Count one receptor tetramer in a
contact. Immediate summed sodium conductance at equal local totals
should remain unchanged. Only free receptor can escape this patch.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_gria2 import LocalGlua2, local, outside, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PostsynapticEncounter(SkaPairing):
    source = (
        "Q9H7V2 PMID 20152115 SynDIG1 interaction and clustering "
        "of AMPA receptors. doi:10.1371/journal.pone.0066171 found "
        "no direct trafficking or gating effect. Restrict to a "
        "hypothetical reversible contact in nascent patches with "
        "the same conductance. Assume transfer to the mobile local "
        "pool before diffusion or uptake, no alteration of transport "
        "enzymes. Borrow 1/(U T) association and 2 T dwell. Keep "
        "site abundance fixed during brief exposure."
    )


site = cell.stock(cytosol, "dendritic_syndig1", U)
held = cell.stock(cytosol, "postsynaptic_syndig1_glua2", U)
parts: tuple[Component, ...] = (
    PostsynapticEncounter(first=site, second=local, pair=held),
    LocalGlua2(receptors=held, ligand=outside, bath=sodium_out, cyt=sodium_in).named("syndig1_current"),
)
start: dict[Stock, Quantity] = {site: 0 * U, held: 0 * U}
