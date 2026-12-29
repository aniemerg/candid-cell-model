"""UPB-Q3SXY8-Q9NQC8. IFT-B trains carry periciliary ARL13B into the cilium.

PMID 24339792 (Cevik et al. 2013, PLoS Genet; C. elegans neurons and
mammalian cells). Human ARL13B associates with IFT-B complexes through
IFT46 and IFT74, ARL-13 moves in an IFT-like manner, and IFT genes
mainly drive its ciliary entry or retention by active transport.
Without them it accumulates at the periciliary membrane. The other
listed record, PMID 25860617, concerns TTC proteins and says nothing
about this pair.

l01_ift140 already loads periciliary ARL13B on TULP3 and IFT-A. Add
the IFT-B route beside it. Basal launch capacity of l11_cplane stands
for completed B1:B2 units, each holding one IFT46 and one IFT74 from
l12_ift52 and l01_ift81_core. Periciliary ARL13B leaves with a
kinesin-2 train and arrives as membrane ARL13B of l01_arl13b, the
anchor that retains INPP5E.

Compare ciliary ARL13B, tethered INPP5E and ciliary PI4P as launch
capacity or KIF3 varies at matched periciliary ARL13B and TULP3. Which
of IFT46 or IFT74 makes the contact is not separated. Retention inside
the cilium by IFT is not modeled, only entry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_arl13b import anchor
from runs.contributions.l01_ift140 import surface
from runs.contributions.l08_kif3 import motor
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_cplane import slots


class TrainEntry(Component):
    source = (
        "PMID 24339792, qualitative. No rate or affinity was taken "
        "from it. Borrow the l11_cplane launch law: 1/(U³ T) in "
        "kinesin, launch capacity and ATP, one ATP budget unit per "
        "trip, stable basal capacity and rapid kinesin reuse. Launch "
        "capacity and motor are read and not held. That read absorbs "
        "cargo loading on IFT46 and IFT74, the train run and "
        "unloading onto the membrane."
    )
    cargo: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * U * T), nonnegative=True)
    depart = cycle(rate=turnover * motor * slots * cargo * atp,
                   per_cycle=[move(1, cargo, inside), move(1, atp, adp)],
                   publish_extent=True)


parts: tuple[Component, ...] = (
    TrainEntry(cargo=surface, slots=slots, motor=motor, inside=anchor,
               atp=atp_c, adp=adp_c).named("l12_ift46_arl13b_entry"),
)
# No new stock. One ARL13B is counted across periciliary, TULP3-loaded,
# membrane and INPP5E-tethered forms, as in l01_ift140.
start: dict[Stock, Quantity] = {}
