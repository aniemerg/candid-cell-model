"""Q96NB1. Compare OFD1 clearance and C2CD3 capture after replacing
a fraction of initially available PCM1 sites with dispersed sites.
Include dispersed, vacant and all cargo-bound sites in the PCM1 balance.
The OFIP:FOR20 destination tag is retained, never charged a second time.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ofip import satellite_pair
from runs.contributions.l12_c2cd3_capture import slots, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteRecovery(Component):
    source = (
        "PMID 20551181, RPE1 FOR20 loss shifts PCM1 toward soluble material. "
        "PMID 26643951 supports OFIP-associated localization. Assume "
        "satellite-directed FOR20 promotes recapture on tracks with no "
        "direct binding requirement. Borrow 1 U polymer half-effect and "
        "1/(U T) capture from C2CD3, assume slower 10 T vacant residence. "
        "Treat occupied sites as stable until cargo release."
    )
    directed: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    dispersed: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    recovery = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    scatter = flow(source=vacant, target=dispersed, rate=off * vacant)
    restore = flow(source=dispersed, target=vacant,
                   rate=recovery * directed * dispersed * tracks / (half + tracks),
                   publish_total=True)


dispersed = cell.stock(cytosol, "dispersed_pcm1_sites", U)
parts: tuple[Component, ...] = (
    SatelliteRecovery(directed=satellite_pair, tracks=polymer, dispersed=dispersed, vacant=slots),
)
start: dict[Stock, Quantity] = {dispersed: 0 * U}
