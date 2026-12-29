"""UPB-Q07157-Q9Y5S2. ZO-1 holds CDC42-primed MRCK beta at the lamella.

PMID 21240187 (Huo et al. 2011, EMBO J 30:665; migrating cultured cells,
COS cells and structural work). ZO-1 binds MRCK beta directly at the
leading edge. The closed kinase must be primed by CDC42 before ZO-1 can
bind. The complex enriches MRCK beta in lamellae, and disrupting it
inhibits MRCK beta dependent migration. The second cited record,
PMID 20093627, reports the Myozap and ZO-1 contact and is not used.

l12_mrckb gates light-chain marking by CDC42-GTP as rapid dilute
recruitment with no scaffold. Add the scaffold-held branch. Mobile ZO-1
that is not docked at a junction captures primed kinase. Held kinase
keeps cortical access after the CDC42 gate and marks the same light
chain. Held ZO-1 is unavailable for junction docking in l02_tjp1 and
for the connexin routes that draw on the same mobile pool.

Conditional on a migrating cell with active MRCK beta and CDC42-GTP.
Compare light-chain marking and junction docking as mobile ZO-1 varies
at matched kinase and CDC42. No migration speed or force is inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_mypt1 import modified, plain
from runs.contributions.l02_tjp1 import mobile
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_fgd5 import gtp
from runs.contributions.l12_mrckb import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LamellarScaffold(Component):
    source = (
        "PMID 21240187, qualitative. All rates are assumed on the "
        "illustrative U, T scale. CDC42-GTP primes without being held "
        "or depleted, half-effective at 1 U as in l12_mrckb. Borrow ZO-1 "
        "junction docking 1/(U T) and 2 T residence from l02_tjp1. "
        "Whether the complex outlasts CDC42-GTP is not reported. Assume "
        "it does for one residence. Held kinase marks at the l12_mrckb "
        "2/(U² T) limit for saturating CDC42. Kinase is retained."
    )
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(2 / (U * U * T), nonnegative=True)
    dock = cycle(rate=capture * kinase * scaffold * signal / (half + signal),
                 per_cycle=[move(1, kinase, held), spend(1, scaffold)], publish_extent=True)
    leave = cycle(rate=release * held,
                  per_cycle=[move(1, held, kinase), form(1, scaffold)])
    mark = cycle(rate=activity * held * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)


held = cell.stock(cytosol, "lamellar_tjp1_mrck_beta", U)
parts: tuple[Component, ...] = (
    LamellarScaffold(kinase=active, signal=gtp, scaffold=mobile, held=held,
                     plain=plain, marked=modified, atp=atp_c, adp=adp_c).named("l12_tjp1_mrckb_lamella"),
)
# Held counts one ZO-1 and one MRCK beta. The 0.1/T loss in l12_mrckb acts
# on free kinase only. Measured hepatocyte half-lives (PMID 29449567, Data 2:
# TJP1 37.4 and 34.9 h, CDC42BPB 56.1 and 49.4 h) are both long beside this
# exchange. They have no mapping to T and are not used as rates here.
start: dict[Stock, Quantity] = {held: 0 * U}
