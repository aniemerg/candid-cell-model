"""UPB-O14925-Q99595: resolve TIMM17A in the TIM23 channel core.

The UniProt record pairs TIMM23 O14925 with TIMM17A Q99595 under
assembly, citing PMID 15044455 (human TIM23 translocase
composition; cited from the record, not re-read in this session).
TIM17 and TIM23 are the two core membrane subunits of the
presequence translocase, so this is membership in one channel, not
a regulatory contact between two otherwise separate proteins.

l03_timm23_import already completes a channel from one inserted
TIMM23 and one preassembled set, and the resulting slot
(free_timm23_pam, declared with its start and policy by l03_p5cs)
limits ALDH18A1 import there. The partner set absorbed every other
subunit including TIMM17A, so a channel could close however little
TIMM17A there was. This module adds the step before that closure:
inserted TIMM23 pairs with a free TIMM17A chain to give the core
pair, and l03_timm23_import then completes the channel from the
pair instead of from bare TIMM23. Its generic PamCompletion class
is reused by five other modules and is left untouched.

What another component sees. A channel built this way carries its
TIMM17A away, so the pool falls as channels are built; with the
pool empty, inserted TIMM23 accumulates, no pair forms, no new
slot appears, and that holds back the P5CS import which reads
those slots, and with it matrix proline synthesis. Pre-existing
slots (1 U at the start in l03_p5cs) already contain their TIMM17A
and are not counted again here.

Values. Measured: none for this chain. The evidence packet gives
TIMM23 copies per hepatocyte (9.4e4, Niu et al. PMID 35579278 EV2
Tab3 row 2145) but nothing for TIMM17A, and no half-life, so no
copy number is mapped to U. Assumed: a resting 1 U free chain with
a balanced effective supply and a borrowed 20 T mean life, the
inserted-carrier lifetime used in l03_sfxn2 and for ANT1. The
supply absorbs transcription, translation, TOM entry and TIM22
insertion of TIMM17A, none of which are resolved; starting at 1 U
with the pairing rate below leaves the illustrative channel pulse
of l03_timm23_import where it was, so the knob this adds is
setting the chain to zero.

Implemented and not executed: no run supports these amounts.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorePairing(Component):
    """One inserted TIMM23 and one TIMM17A chain make the core pair.

    Both subunits are built in, so neither is retained: the pair
    carries them until l03_timm23_import closes the channel.
    """

    source = (
        "UPB-O14925-Q99595, PMID 15044455 from the record: TIMM17A and "
        "TIMM23 are the two core membrane subunits, taken 1:1, which is "
        "membership rather than a measured stoichiometry in human cells. "
        "Assumed 1/(U T) encounter, the one-T stage used for the other "
        "steps of this import route, so the pair forms as fast as the "
        "stages around it and does not become the limiting step on its "
        "own. No measured association rate for the pair."
    )
    subunit: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=binding * subunit * chain,
                 per_cycle=[move(1, subunit, pair), spend(1, chain)], publish_extent=True)


# One declaration, one start and one policy per stock, all here.
# l03_timm23_import imports these and adds neither.
free = cell.stock(matrix, "free_timm17a", U)
core = cell.stock(matrix, "timm17a_timm23_core_pair", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("free_timm17a_access"),
    synthesis(free, 0.05 * U / T, source="Assumed balanced delivery holding 1 U free chain."),
    degradation(free, 0.05 / T, source="Borrowed 20 T inserted-carrier lifetime; no measured value."),
)
start: dict[Stock, Quantity] = {free: 1 * U, core: 0 * U}
