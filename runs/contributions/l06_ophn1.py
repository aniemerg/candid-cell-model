"""O60890. After an OPHN1 pulse at matched surface GluA1 vary free
endophilin A3 and compare GluA1 moved to endosomes, the endophilin
left for EPN3-coated pits and membrane RhoA-GTP. OPHN1 recruits one
endophilin A3 through its proline-rich tail, and the pair adds a
GluA1 uptake route on top of the basal one. Free and endophilin-held
OPHN1 both reset RhoA-GTP, so holding does not change GAP access by
construction. OPHN1 and endophilin are retained through every uptake
and every reset. Postsynaptic mGluR-LTD context, conditional on the
OPHN1 supply. Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_arhgap18 import signal, membrane, phosphate_c
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_dlc1 import LocalHydrolysis
from runs.contributions.l08_gria1 import surface, internal
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_sh3gl3 import a3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndophilinHold(TransContact):
    source = (
        "Nadif Kasri 2011 Neuron 72:300 (rodent hippocampal neurons, "
        "as recalled, not re-read here) OPHN1 binds endophilin A2 and "
        "A3 and that contact is needed for AMPA receptor uptake in "
        "mGluR-LTD. A3 is used because its free pool already has a "
        "policy (sh3gl3_access). A2 is equally supported and left "
        "out. No affinity is reported. Assumed 1:1, 1/(U T) capture "
        "and 2 T residence from the borrowed contact class."
    )


class AssistedUptake(Component):
    source = (
        "Same study: receptor internalization fails without the "
        "OPHN1 endophilin contact, with no rate given. PMID 24966368 "
        "(Nakano-Kobayashi 2014) places OPHN1 at the spine endocytic "
        "zone through Homer1b/c, which has no stock here and is "
        "folded into this route. Assumed: at 1 U of the pair the "
        "added uptake equals the 0.4/T basal GluA1 retrieval of "
        "l12_prrt1. Internal GluA1 returns by the existing routes."
    )
    pair: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    uptake = parameter(0.4 / (U * T), nonnegative=True)
    enter = flow(source=exposed, target=internal, rate=uptake * pair * exposed, publish_total=True)


class SynapticRhoReset(LocalHydrolysis):
    source = (
        "PMID 9582072 (Billuart 1998) OPHN1 is a RhoGAP, active on "
        "RhoA, Rac1 and Cdc42 in vitro. RhoA is selected here and the "
        "others are left out, not set to zero. Borrowed ARHGAP18 "
        "1/(U T) dilute coefficient, water buffered."
    )


# Owned here: free OPHN1 and its endophilin-held form. Endophilin A3,
# GluA1, RhoA and phosphate keep their owners and policies (sh3gl3_access,
# the l12_akap5_gria1 share on surface GluA1, rhoa_gtp_access).
free = cell.stock(cytosol, "postsynaptic_ophn1", U)
held = cell.stock(cytosol, "ophn1_sh3gl3", U)
parts: tuple[Component, ...] = (
    EndophilinHold(receptor=free, sites=a3, occupied=held).named("l06_ophn1_endophilin_hold"),
    AssistedUptake(pair=held, exposed=surface, internal=internal).named("l06_ophn1_glua1_uptake"),
    *(SynapticRhoReset(local=state, loaded=signal, resting=membrane, pi=phosphate_c).named(label)
      for state, label in ((free, "l06_ophn1_free_rhoa_reset"), (held, "l06_ophn1_held_rhoa_reset"))),
    Access(pool=free).named("l06_ophn1_free_access"),
    synthesis(free, 0 * U / T, source="Optional activity-driven OPHN1 supply. No Translation makes it yet."),
    degradation(free, 0.1 / T, source="Borrow free ARHGAP18 lifetime 10 T. Held form protected."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
