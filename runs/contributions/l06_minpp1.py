"""ER luminal phosphate competition on an explicitly accessible IP5 pulse.

Vary MINPP1 activity at equal cytosolic glucose-6-phosphate and luminal
Ins(1,3,4,5,6)P5. Follow G6PT exchange and cytosolic pentose entry. Count
IP5 + IP4, and released phosphate across lumen and cytosol. No assumption
that cytosolic higher inositol phosphates cross into the ER.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l10_agl as cyt, l10_adpgk as er
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalPhosphate(Component):
    source = (
        "Q9UNW1 row 761845 (IDA), RHEA:77143, 3-phosphate removal gives "
        "Ins(1,4,5,6)P4. ER lumen row 761862 (ISS). PMID 18337460 G6PT "
        "proteoliposomes support phosphate-linked exchange. Assume 1:1 "
        "and a short inward G6P pulse with negligible backflux. Coupling "
        "through a common accessible Pi pool is hypothetical. Buffer water."
    )
    phosphatase: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    ip5: Stock = reads_amount(U)
    ip4: Stock = reads_amount(U)
    pi_er: Stock = reads_amount(U)
    pi_c: Stock = reads_amount(U)
    g6p_c: Stock = reads_amount(U)
    g6p_er: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    remove = cycle(
        rate=cleavage * phosphatase * ip5,
        per_cycle=[move(1, ip5, ip4), form(1, pi_er)], publish_extent=True,
    )
    exchange = cycle(
        rate=transport * carrier * g6p_c * pi_er,
        per_cycle=[move(1, g6p_c, g6p_er), move(1, pi_er, pi_c)], publish_extent=True,
    )


minpp1 = cell.stock(cytosol, "er_active_minpp1", U)
g6pt = cell.stock(cytosol, "er_active_g6pt", U)
ip5 = cell.stock(cytosol, "er_ins_13456_p5", U)
ip4 = cell.stock(cytosol, "er_ins_1456_p4", U)
pi = cell.stock(cytosol, "er_luminal_phosphate", U)
reaction = LuminalPhosphate(phosphatase=minpp1, carrier=g6pt, ip5=ip5, ip4=ip4,
                            pi_er=pi, pi_c=phosphate_c, g6p_c=cyt.g6p, g6p_er=er.g6p)
# ER prefix follows l10_adpgk. Unit-input rates of 1/T and tenfold
# slower protein replacement are illustrative. No added IP5 by default.
parts: tuple[Component, ...] = (reaction, *(
    part for protein in (minpp1, g6pt) for part in (
        synthesis(protein, 0.1 * U / T, source="Effective delivery and maturation."),
        degradation(protein, 0.1 / T, source="Assume 10 T lifetime."),
    )
))
start: dict[Stock, Quantity] = {minpp1: 1 * U, g6pt: 1 * U, ip5: 0 * U, ip4: 0 * U, pi: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=minpp1).named("bl_l06_minpp1_minpp1_access"),
)


from runs.protein_lifetimes import lifetime as measured_lifetime

life_minpp1 = measured_lifetime("MINPP1", minpp1)
parts = life_minpp1.renew(parts)
start.update(life_minpp1.start)
