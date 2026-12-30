'Human Complex Portal CPX-6470, complex-9606.tsv line 852. bZIP transcription factor complex, ATF3-CEBPB. CEBPB P17676 x1, ATF3 P18847 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 32922364, 28186491, 23661758.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown. Restrict CEBPB to the nuclear LAP
# translation product. Its isoform identity is assumed.
# How does this pair affect the availability of the LAP form of CEBPB for the DAPK1 element and
# ATF3 for ATF2 pairing? Record only the pair and its release. Do not assign a promoter, action
# on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 10 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_6407 import right as right
from runs.contributions.l04_cebpb import products as cebpb_isoforms
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-6470, complex-9606.tsv line 852. bZIP transcription factor complex, ATF3-CEBPB. CEBPB P17676 x1, ATF3 P18847 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 32922364, 28186491, 23661758. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.1 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


left = cebpb_isoforms["lap"]
pair = cell.stock(nucleus, "cpx_6470_cebpb_atf3", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_6470_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
