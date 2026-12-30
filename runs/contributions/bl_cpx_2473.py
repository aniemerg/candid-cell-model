'Human Complex Portal CPX-2473, complex-9606.tsv line 2235. bZIP transcription factor complex, BACH2-NFE2L1. NFE2L1 Q14494-PRO_0000443103 x1, BACH2 Q9BYV9 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 28186491, 23661758, 20102225.'

# Only the free nuclear bZIP heterodimer is counted. Interaction evidence supports pairing.
# Cellular abundance, affinity and occupancy are unknown. Q14494-PRO_0000443103 has a human
# GO:0000978 annotation, PMID 8932385. Assume the DDI2-released C-terminal cohort, PMIDs
# 27528193 and 32521225, is competent for rapid nuclear access after processing. The released
# N-terminal material remains separate. No free chains arise from the unprocessed
# membrane-bound form.
# How does this pair affect the availability of processed NFE2L1 for alternative bZIP pairing
# and BACH2 for MAFG pairing? Record only the pair and its release. Do not assign a promoter,
# action on DNA or a specific downstream target.
# Existing pools retain their original inputs. An initially empty precursor requires its own
# source or optional cohort. Amounts U and times T are illustrative. All rates are assumed.

# The assembly consumes one unit of each input and returns both input units on release.
# Free-chain loss excludes the assembled cohort.
# Assume dilute association between the free inputs with negligible crowding over the interval.
# Assume dissociation on a 16.7 T mean time scale before competing draws.

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.bl_cpx_2485 import right as right
from runs.contributions.l09_ddi2 import carboxyl as left
from runs.nuclear_inventory import cell, nucleus


class Assembly(Component):
    source = 'Human Complex Portal CPX-2473, complex-9606.tsv line 2235. bZIP transcription factor complex, BACH2-NFE2L1. NFE2L1 Q14494-PRO_0000443103 x1, BACH2 Q9BYV9 x1. ECO:0000353(physical interaction evidence used in manual assertion). Entry references, PMIDs 28186491, 23661758, 20102225. Assumed collision kinetics in U and T.'
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(0.12 / (U * T), nonnegative=True)
    off_rate = parameter(0.06 / T, nonnegative=True)
    associate = cycle(
        rate=on_rate * left * right,
        per_cycle=[spend(1, left), spend(1, right), form(1, pair)], publish_extent=True,
    )
    dissociate = cycle(
        rate=off_rate * pair,
        per_cycle=[spend(1, pair), form(1, left), form(1, right)], publish_extent=True,
    )


pair = cell.stock(nucleus, "cpx_2473_nfe2l1_bach2", U)
route = Assembly(
    left=left, right=right, pair=pair,
).named("cpx_2473_assembly")
parts: tuple[Component, ...] = (
    route,
)
start: dict[Stock, Quantity] = {
    pair: 0 * U,
}
