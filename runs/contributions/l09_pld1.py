"""OmniPath P54646-Q13393. PMID 20231899, AMPK-dependent
PLD1 activation in glucose-deprived muscle cell models. Use a
conditional membrane-recruited population and the existing
alpha2-beta2-gamma1 trimer. Human S505 assignment and magnitude
of gain are extrapolations. No inference of direct glucose flux.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_pld2 import SurfaceHydrolysis, inner, pa, pip2, choline
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l05_gamma1 import active, atp_c, adp_c, amp
from runs.contributions.l10_alpha2 import active as gamma3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PLD1Hydrolysis(SurfaceHydrolysis):
    source = (
        "Borrow PLD2 reaction and PIP2 gate, assuming permissive ARF "
        "and rapid localization. Assume marked PLD1 matches PLD2 at "
        "1/(U T) and basal PLD1 has half that efficiency."
    )


class PLD1Activation(AMPKInput):
    source = (
        "PMID 20231899. Borrow l05_gamma1 AMP gain and basal 0.4/T "
        "at unit trimer and ATP. Keep S505 phosphate until turnover."
    )


basal = cell.stock(cytosol, "surface_pld1", U)
marked = cell.stock(cytosol, "surface_pld1_s505p", U)
parts: tuple[Component, ...] = (
    # OmniPath Q9UGI9-Q13393. Compare the optional alpha2-beta1-
    # gamma3 cohort with gamma1. Gamma3 is regulatory, alpha2 is
    # catalytic. Assume comparable basal transfer and negligible
    # AMP gain per PMID 26542978 at 5 mM ATP. Do not assume beta1
    # predominates in muscle. Both trimer inputs default to zero.
    PLD1Activation(trimer=gamma3, kinase=basal, marked=marked, signal=amp, boost=0,
                   atp=atp_c, adp=adp_c).named("ampk_a2b1g3_pld1"),
    PLD1Activation(trimer=active, kinase=basal, marked=marked, signal=amp, boost=9,
                   atp=atp_c, adp=adp_c).named("ampk_a2b2g1_pld1"),
    *(PLD1Hydrolysis(active=s, substrate=inner, permissive=pip2, backbone=pa, head=choline,
                     activity=k / (U * T)).named(label)
      for s, k, label in ((basal, 0.5, "basal_pld1"), (marked, 1, "marked_pld1"))),
    Access(pool=basal).named("pld1_marking_access"),
    synthesis(basal, 0 * U / T, source="Optional competent surface pulse."),
    *(degradation(s, 0.05 / T, source="Borrow PLD2 20 T lifetime.") for s in (basal, marked)),
)
start: dict[Stock, Quantity] = {basal: 0 * U, marked: 0 * U}
