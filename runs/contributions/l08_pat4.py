"""Q6YBV0 lysosome membrane scenario. Human PAT4 in Xenopus oocytes
(PMID 21097500) showed neutral, sodium-independent transport without
proton coupling. Transfer the packet 1.7 µM Trp and 3.1 µM Pro scales
to illustrative equal reference pools at 1 µM/U. These are affinity
proxies from surface assays, not measured lysosomal kinetics.

PAT4 shares lumen proline with proton-coupled PAT1. WARS1 and EPRS1
draw on the cytosolic products for charging. Include reverse flux and
track each amino acid separately across membranes. No pH extrapolation.

The same study tested which amino acids PAT4 actually carries and found
significant uptake only for proline, tryptophan and alanine, with glycine
and cysteine giving none, and it reports an alanine inhibition constant of
1.48 mM. The third substrate is now carried here as well, between the
lysosomal alanine of l08_pat1_gly and the cytosolic alanine of l11_lat2,
competing for the same carrier. So PAT4 now also feeds the pool that AARS1
charges and that the proton-coupled PAT1 route moves, and a lumenal alanine
load slows its proline and tryptophan transport. Implemented, not exercised.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_pat1 import lumen, free
from runs.contributions.l08_pat1_gly import l_lumen
from runs.contributions.l11_lat2 import alanine
from runs.contributions.l06_wars1 import trp
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PatFourTransport(Component):
    source = (
        "Assume mutually exclusive access on both sides with symmetric "
        "affinities and 1/T maximum turnover. The three substrates the "
        "assay found are carried; the amino acids that inhibited without "
        "measurable uptake are left out, so they do not occupy the "
        "carrier here. The alanine constant, 1.48 mM from PMID 21097500, "
        "is a surface inhibition value put on the same 1 micromolar per U "
        "scale as the other two, which makes it a weak competitor at these "
        "reference pools, not a measured lysosomal constant."
    )
    carrier: Stock = reads_amount(U)
    pl: Stock = reads_amount(U)
    pc: Stock = reads_amount(U)
    wl: Stock = reads_amount(U)
    wc: Stock = reads_amount(U)
    al: Stock = reads_amount(U)
    ac: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    kp = parameter(3.1 * U, within=(0.001, 1000))
    kw = parameter(1.7 * U, within=(0.001, 1000))
    ka = parameter(1480 * U, within=(0.001, 100000))
    _rate = turnover * carrier / (1 + (pl + pc) / kp + (wl + wc) / kw + (al + ac) / ka)
    give_trp = cycle(rate=_rate * wl / kw, per_cycle=[move(1, wl, wc)], publish_extent=True)
    take_trp = cycle(rate=_rate * wc / kw, per_cycle=[move(1, wc, wl)], publish_extent=True)
    give_pro = cycle(rate=_rate * pl / kp, per_cycle=[move(1, pl, pc)], publish_extent=True)
    take_pro = cycle(rate=_rate * pc / kp, per_cycle=[move(1, pc, pl)], publish_extent=True)
    give_ala = cycle(rate=_rate * al / ka, per_cycle=[move(1, al, ac)], publish_extent=True)
    take_ala = cycle(rate=_rate * ac / ka, per_cycle=[move(1, ac, al)], publish_extent=True)


carrier = cell.stock(lysosome, "active_pat4", U)
local = cell.stock(lysosome, "tryptophan", U)
route = PatFourTransport(carrier=carrier, pl=lumen, pc=free, wl=local, wc=trp,
                         al=l_lumen, ac=alanine)
parts: tuple[Component, ...] = (
    route, Access(pool=lumen).named("lysosomal_pro_access"), Access(pool=free).named("cytosolic_pro_access"),
    # The proton-coupled route of l08_pat1_gly and this one both move the
    # lysosomal alanine pool, so it needs one shared policy; the cytosolic
    # pool keeps the one l06_aars1 declares.
    Access(pool=l_lumen).named("lysosomal_ala_access"),
    synthesis(carrier, 0 * U / T, source="Optional lysosomal cohort only."),
    degradation(carrier, 0.05 / T, source="Borrow PAT1 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, local: 0 * U}
