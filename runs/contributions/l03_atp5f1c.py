"""P36542 ATP5F1C with P30049 ATP5F1D and P56381 ATP5F1E: the central stalk.

Complex Portal CPX-6151 (human table line 697, ECO:0005547) resolves
the F1 copy numbers as three ATP5F1A, three ATP5F1B and one each of
ATP5F1C, ATP5F1D and ATP5F1E. Other subunits are unresolved there.
PMID 25938092, PMID 26297831. The cell already pairs alpha with beta
(l03_atp5f1b, l02_atpaf2), reserves OSCP (l03_atp5po), builds the c8
ring (l03_atp5mc1) and docks ATP6 and ATP8 (l03_mtatp6). The gamma,
delta and epsilon chains were hidden in one unsourced partner set, so
none of them could limit assembly.

Here one of each chain forms a central stalk, and a stalk joins one
peripheral set of b, d and F6 to give the partner set that OSCP then
completes. Each finished complex therefore needs one of each central
chain, and the scarcest of gamma, delta, epsilon or the peripheral
set limits new complex V, which l10_respiration uses to turn ADP and
phosphate into ATP. The order is bookkeeping. In human cells F1 with
its central stalk and the peripheral stalk form as separate modules
(PMC5866602, PMC8020751), which this does not resolve.

Closed pulse inputs as in the neighboring files. All chains start
empty with no supply or loss, so nothing forms without a scenario
input. MT-ATP8 at 1.59e6 copies per primary hepatocyte (Niu et al.,
PMID 35579278, EV2 Tab3 row 3086) is the only abundance supplied and
is not mapped to U. No half-life was supplied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_atp5po import rest
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class CentralStalk(Component):
    source = (
        "Assumed. One each of gamma, delta and epsilon in one lumped "
        "step, 1 U/T at unit chains, without an assembly order. Then "
        "1 T pairing with a peripheral set at unit partners, as for "
        "OSCP reservation in l03_atp5po. Stable over the pulse."
    )
    gamma: Stock = reads_amount(U)
    delta: Stock = reads_amount(U)
    epsilon: Stock = reads_amount(U)
    stalk: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=k * gamma * delta * epsilon,
                 per_cycle=[spend(1, gamma), spend(1, delta), spend(1, epsilon), form(1, stalk)],
                 publish_extent=True)
    pair = cycle(rate=binding * stalk * peripheral,
                 per_cycle=[spend(1, stalk), spend(1, peripheral), form(1, partners)],
                 publish_extent=True)


gamma, delta, epsilon, stalk, peripheral = states = tuple(
    cell.stock(matrix, name, U) for name in (
        "free_atp5f1c", "free_atp5f1d", "free_atp5f1e", "atp_synthase_central_stalk",
        "atp_synthase_b_d_f6_sets",
    )
)
parts: tuple[Component, ...] = (
    CentralStalk(gamma=gamma, delta=delta, epsilon=epsilon, stalk=stalk, peripheral=peripheral,
                 partners=rest).named("l03_atp_synthase_central_stalk"),
)
# Illustrative. With alpha, beta, OSCP, c subunits, ATP6 and ATP8
# supplied, pulse two of the central chains at 1 U and the third at
# less, and compare new complex V and ATP made. Each chain total is
# free plus stalks plus one per partner set formed.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
