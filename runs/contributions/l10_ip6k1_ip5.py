"""R-HSA-1855223. Cytosolic IP6K1 makes PP-InsP4 from InsP5.

At equal IP6K1 compare 5-IP7 formation and IPPK delivery of IP6 as the
pentakisphosphate pool varies. InsP5 and InsP6 compete for the one
IP6K1 site, so InsP5 slows 5-IP7 formation in l10_nudt4 while its own
conversion takes it away from IPPK. DIPP1 in l11_nudt3 returns PP-InsP4
to InsP5 with one free phosphate, so a full pass costs one ATP. The
product is also the substrate of the second pyrophosphorylation in
l10_nuclear_ppip4. Each step keeps the inositol ring. IP6K1 is retained.
Until now only nuclear IP6K2 made PP-InsP4 here. Implemented and
parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nudt4 import ip6, ip6k1
from runs.contributions.l11_nudt3 import product as ip5, substrate as pp_ip4


class PentakisphosphateKinase(Component):
    source = (
        "Reactome R-HSA-1855223 with Q92551. Saiardi et al. 2000 J "
        "Biol Chem 275:24686 (PMID 10827188), mammalian type 1 InsP6 "
        "kinase: InsP5 is phosphorylated to PP-InsP4 with Km 1.2 "
        "micromolar against 6.7 micromolar for InsP6, and the two "
        "compete. The type 2 kinase is more specialized for InsP6. "
        "Measured: the two Km values, 12 U and 67 U at the 0.1 "
        "micromolar per U scale of l12_ip6k2. "
        "Borrowed: the 0.5/(U² T) InsP6 coefficient of l10_nudt4 at "
        "low occupancy. "
        "Assumed: equal catalytic efficiency for the two substrates, "
        "since the maximal rates are not taken from the paper. At "
        "equal maximal rate the Km ratio would favor InsP5 5.6 times. "
        "Positional isomers stay pooled as in l11_nudt3. IP6K3 is "
        "listed by Reactome and left out without InsP5 kinetics."
    )
    kinase: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    km_five = parameter(12 * U, within=(0.001, 1000))
    km_six = parameter(67 * U, within=(0.001, 1000))
    pyrophosphorylate = cycle(
        rate=activity * kinase * five * atp / (1 + five / km_five + six / km_six),
        per_cycle=[move(1, five, product), move(1, atp, adp)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    PentakisphosphateKinase(kinase=ip6k1, five=ip5, product=pp_ip4, six=ip6, atp=atp_c,
                            adp=adp_c).named("l10_ip6k1_insp5_kinase"),
)
start: dict[Stock, Quantity] = {}
