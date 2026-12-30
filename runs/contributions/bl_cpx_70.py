'Human Complex Portal CPX-70, complex-9606.tsv line 20. bZIP transcription factor complex, CEBPB-DDIT3. CEBPB P17676 x1, DDIT3 P35638 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23850759, 8657121, 28186491.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown. Restrict CEBPB to the nuclear LAP
# translation product. Its isoform identity is assumed.
# How does this pair affect the availability of the LAP form of CEBPB for the DAPK1 element and
# DDIT3 for ATF4 pairing? Record only the pair and its release. Do not assign a promoter,
# action on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 0.8 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 12.5 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_6543 import right as right
from runs.contributions.l04_cebpb import products as cebpb_isoforms
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-70, complex-9606.tsv line 20. bZIP transcription factor complex, CEBPB-DDIT3. CEBPB P17676 x1, DDIT3 P35638 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23850759, 8657121, 28186491. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.35 / (U * T), nonnegative=True)
    off_rate = parameter(0.08 / T, nonnegative=True)
    scale = parameter(0.8 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


left = cebpb_isoforms["lap"]
pair = cell.stock(nucleus, "cpx_70_cebpb_ddit3", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_70_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
