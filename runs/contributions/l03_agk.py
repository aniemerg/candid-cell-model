"""CPX-6124 human TIM22 carrier translocase. Make AGK a counted subunit.

Complex Portal CPX-6124 (ECO:0000353, human table line 1980) lists
TIMM22 Q9Y584 x1, TIMM29 Q9BSF4 x1, AGK Q53H12 x1, TIMM10B Q9Y5J6 x1,
TIMM9 Q9Y5J7 x5 and TIMM10 P62072 x6. Human cryo-EM, PMID 32901109:
the TIMM29 intermembrane domain connects AGK and the
TIM9-TIM10-TIM10B hexamer to TIMM22. PMIDs 28712726 and 28712724,
human cells lacking AGK: less TIM22 complex and slower carrier
import, with the lipid kinase activity dispensable for that role.

l03_timm22 already joins TIMM22, TIMM29 and one complement unit into
a free groove, and l03_timm10b builds the hexamer from the pair
units and TIMM10 that soluble rings in l02_timm10 also need. AGK was
absorbed in that unit. Here one free AGK and one hexamer make the
complement, so AGK supply can limit new grooves and every TIM22
client behind them. No assembly order is asserted by this pairing.

The second TIM9:TIM10 hexamer in CPX-6124 (the further 3 TIMM9 and
3 TIMM10) is not debited. It may be the soluble client ring caught
docked, which l03_timm9 already returns to free slots on handoff.
Treating it as resident would count that ring twice. Unresolved.
AGK lipid kinase turnover (R-HSA-5696074) is not modeled here and
would reuse this stock. IMS-facing stocks are indexed by matrix.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_timm10b import hexamer
from runs.contributions.l03_timm22 import partners
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AgkComplement(Component):
    source = (
        "CPX-6124 one AGK per TIM9-TIM10-TIM10B hexamer. Assumed one T "
        "at unit inputs, the carrier handoff scale used in l03_timm22. "
        "Irreversible over this pulse. Kinase activity plays no part."
    )
    kinase: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=pairing * kinase * hexamer,
                 per_cycle=[spend(1, kinase), spend(1, hexamer), form(1, complement)],
                 publish_extent=True)


agk = cell.stock(matrix, "ims_free_agk", U)
# Mathieson PMID 29449567 Data 2 row 128, non-dividing human
# hepatocytes, gene level: 138.431 and 134.274 h, mean 136.35 h.
# Measured half-life, assumed 10 min per T as in l03_rna19. Applied
# to unassembled AGK only. Groove loss stays with l03_timm22.
loss = 0.693147 / (136.35 * 6 * T)
parts: tuple[Component, ...] = (
    AgkComplement(kinase=agk, hexamer=hexamer, complement=partners).named("l03b_agk_complement"),
    # Assumed. Balances one U of free AGK at rest. Absorbs transcription,
    # translation, TOM passage and membrane anchoring. No Translation
    # makes AGK. Niu PMID 35579278 gives no AGK copies in the packet,
    # so the U scale is unknown, not zero.
    synthesis(agk, loss * (1 * U), source="Balance assumed unit free AGK."),
    degradation(agk, loss, source="Whole-cell hepatocyte AGK half-life, PMID 29449567."),
    Access(pool=agk).named("l03b_agk_free_access"),
)
# Illustrative. At fixed TIMM10 and TIMM10B pulses lower AGK start
# and supply together and compare complement, new grooves and
# SLC25A20 insertion. The one U reserve exceeds the 0.005 U/T
# hexamer supply over a short pulse, so the hexamer limits first.
# Supplied AGK equals free plus paired plus degraded.
start: dict[Stock, Quantity] = {agk: 1 * U}
