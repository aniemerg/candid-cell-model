"""Q9H221 RHEA:39051. PMID 27144356, human sterol transporter
structure. doi:10.1152/physrev.00019.2011, intestinal brush-border
ABCG5-G8 heterodimer. Use ORP2-delivered membrane cholesterol and
the same finite luminal acceptor phase that supplies NPC1L1.

Supply equal folded chains with an NPC1L1 pulse. Compare NPC1L1
unloading and accessible cholesterol. Include one sterol in each
loaded NPC1L1 and one of each ABC chain per paired, transiting,
surface or retired transporter.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l01_npc1l1 import lumen
from runs.contributions.l03_osbpl2 import surface
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SterolReturn(Component):
    source = (
        "Assume 1 T pairing at unit partner, followed by shared COPII "
        "delivery. Borrow ABCG4 low occupancy exposure rate with immediate "
        "micellar capture. Use one ATP per sterol from RHEA as effective "
        "coupling, buffering water, Mg and protons."
    )
    five: Stock = reads_amount(U)
    eight: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    pair = cycle(rate=association * five * eight,
                 per_cycle=[spend(1, five), spend(1, eight), form(1, paired)])
    export = cycle(rate=activity * active * membrane * atp,
                   per_cycle=[move(1, membrane, lumen), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


five, eight, paired, loaded, outbound, golgi, active = (
    cell.stock(cytosol, name, U) for name in (
        "er_abcg5", "er_abcg8", "er_abcg5_g8", "loaded_abcg5_g8",
        "outbound_abcg5_g8", "golgi_abcg5_g8", "apical_abcg5_g8",
    )
)
route = SterolReturn(five=five, eight=eight, paired=paired, active=active,
                     membrane=surface, lumen=lumen, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    coat.Budding(cargo=paired, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("abcg58_budding"),
    coat.SurfaceDelivery(arrived=golgi, exposed=active).named("abcg58_delivery"),
    *(synthesis(p, 0 * U / T, source="Optional enterocyte subunit cohort.") for p in (five, eight)),
    degradation(active, 0.1 / T, source="Assume ten pairing times of surface residence."),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (five, eight, paired, loaded, outbound, golgi, active)
}
