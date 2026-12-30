'Human Complex Portal CPX-509, complex-9606.tsv line 169. bZIP transcription factor complex, CEBPA-CEBPB. CEBPB P17676 x1, CEBPA P49715 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown. Restrict CEBPA to the nuclear p42
# translation product as an explicit isoform assumption. Restrict CEBPB to the nuclear LAP
# translation product. Its isoform identity is assumed.
# How does this pair affect the availability of the LAP form of CEBPB for the DAPK1 element and
# p42 CEBPA for CDK2 binding? Record only the pair and its release. Do not assign a promoter,
# action on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume shared encounter capacity for the two inputs. At a combined free amount of 1 U the
# association request is half its dilute value. This gives no measured equilibrium constant.
# Assume dissociation on a 10 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_cebpa import p42 as right
from runs.contributions.l04_cebpb import products as cebpb_isoforms
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-509, complex-9606.tsv line 169. bZIP transcription factor complex, CEBPA-CEBPB. CEBPB P17676 x1, CEBPA P49715 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 23661758, 28186491. Assumed limited kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.5 / (U * T), nonnegative=True)
    off_rate = parameter(0.1 / T, nonnegative=True)
    scale = parameter(1 * U, within=(0.05, 5))
    associate = cycle(
        rate=on_rate * left * right / (1 + (left + right) / scale),
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


left = cebpb_isoforms["lap"]
pair = cell.stock(nucleus, "cpx_509_cebpb_cebpa", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_509_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
