"""R-HSA-3257122, second catalyst. Optional SLC37A2 cohort on the ER G6P:Pi exchange.

Q8TED4. PMID 21949678 (reconstituted proteoliposomes with G6PT and
mock controls): SLC37A1 and SLC37A2 are ER-associated,
phosphate-linked antiporters that carry G6P, are insensitive to
chlorogenic acid and do not couple to G6Pase-alpha. The abstract
ranks neither against the other nor against G6PT.

l11_slc37a1 already codes the event for SLC37A1 and reserves one
lumenal phosphate policy for both carriers. This adds the other
carrier as its own enzyme stock on the same law, so the event has
both catalysts and each has its own abundance. Source and
destination change in opposition: one cytosolic G6P enters the lumen
as one lumenal Pi leaves, and the reverse leg runs on lumenal G6P
and cytosolic Pi. Delivered G6P is used by H6PD and the lumenal
phosphatases, returned Pi by cytosolic phosphate consumers. The
carrier is retained. Compare lumenal G6P, H6PD flux and cytosolic
G6P at equal SLC37A1 with and without SLC37A2.

No difference from SLC37A1 is assumed because none is reported.
Pi:Pi exchange moves nothing net and is omitted. Implemented without
execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_minpp1 import pi
from runs.contributions.l10_adpgk import g6p as lumen
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_slc37a1 import PhosphateExchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SlcTwoExchange(PhosphateExchange):
    source = (
        "Q8TED4 RHEA:71535, PMID 21949678. Borrow the l11_slc37a1 "
        "law unchanged: 1:1 antiport, equal reference volumes and "
        "symmetric dilute exchange at 1/(U² T), matching G6PT at "
        "unit inputs. No measured rate is transferred. The lumenal "
        "phosphate policy stays in l11_slc37a1."
    )


active = cell.stock(cytosol, "er_active_slc37a2", U)
parts: tuple[Component, ...] = (
    SlcTwoExchange(carrier=active, inner=lumen, outer=g6p, luminal_pi=pi,
                   cytosolic_pi=phosphate_c).named("l08b_slc37a2_exchange"),
    synthesis(active, 0 * U / T, source="Optional ER cohort with no replenishment."),
    degradation(active, 0.1 / T, source="Borrow the SLC37A1 and G6PT lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
