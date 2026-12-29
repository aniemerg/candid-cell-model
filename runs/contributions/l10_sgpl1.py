"""Compare PCYT2 demand for CTP and SGPP1 return across SK1
turnover. Each C18 sphingosine phosphate supplies a C2 phosphobase
and a C16 unsaturated aldehyde. Keep this distinct from hexadecanal
made from the saturated substrate in l12_sgpl1. MAR20046 returns
the C16 chain to TECR. Compare palmitoyl-CoA supply at fixed SGPL1
with and without cytosolic CoA. One NADH per acid, AMP and PPi per
ligation and one NADPH consumed by the subsequent TECR reaction.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_chkb import phosphoethanolamine
from runs.contributions.l05_tecr import c16
from runs.contributions.l06_acsl1_oleate import LongAcidActivation, ligase, coa, atp_c, amp, ppi
from runs.contributions.l11_hacl2 import dehydrogenase, odd, aldehyde as saturated, nad, nadh
from runs.contributions.l09_sphingosine import s1p
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_sgpl1 import sgpl1
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UnsaturatedSphingoidCleavage(Component):
    source = (
        "O95470 RHEA:33508, Human-GEM MAR00779. Use cytosol-facing "
        "PLP-loaded sites from l12_sgpl1. Borrow the saturated branch "
        "dilute coefficient 1/(U T) for sphingosine 1-phosphate, "
        "assuming low occupancy."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    split = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[move(1, substrate, head), form(1, aldehyde)], publish_extent=True,
    )


class UnsaturatedAldehydeRecovery(Component):
    source = (
        "PMID 22633490 supports ALDH3A2 and ACSL family contribution. "
        "Use l11_hacl2 NAD scale, 1 U competing aldehyde midpoints "
        "and 1/T maximal rate at 1 U NAD. Assume trace trans-2 input "
        "without reciprocal competition. Buffer water and protons."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    c16: Stock = reads_amount(U)
    c17: Stock = reads_amount(U)
    ox: Stock = reads_amount(U)
    red: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    oxidize = cycle(rate=activity * sites * ox * substrate / (1 * U + substrate + c16 + c17),
                    per_cycle=[move(1, substrate, product), move(1, ox, red)], publish_extent=True)


aldehyde = cell.stock(cytosol, "trans_2_hexadecenal", U)
acid = cell.stock(cytosol, "trans_2_hexadecenoate", U)
route = UnsaturatedSphingoidCleavage(enzyme=sgpl1, substrate=s1p, head=phosphoethanolamine, aldehyde=aldehyde)
parts: tuple[Component, ...] = (
    route, Access(pool=s1p).named("cytosolic_s1p_access"),
    UnsaturatedAldehydeRecovery(sites=dehydrogenase, substrate=aldehyde, product=acid,
                                c16=saturated, c17=odd, ox=nad, red=nadh),
    # Choose ACSL1 at the assumed low-load C18:1 rate of 1/(U³ T).
    LongAcidActivation(enzyme=ligase, acid=acid, free=coa, acyl=c16,
                       atp=atp_c, amp=amp, ppi=ppi).named("hexadecenoate_activation"),
)
start: dict[Stock, Quantity] = {aldehyde: 0 * U, acid: 0 * U}
