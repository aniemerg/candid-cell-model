"""ER MINPP1 removes the 3-phosphate of Ins(1,3,4,5)P4, held back by IP5 and IP6.

Reactome R-HSA-1855200, ER lumen, MINPP1 Q9UNW1, in the pathway of
R-HSA-1855163 and R-HSA-1855225. PMID 1653239, enzyme purified
38,000-fold from rat liver, pH 7.4: Ins(1,3,4,5)P4 Km 130 nM and
Vmax 4250 nmol/mg/min, Ins(1,3,4,5,6)P5 Km 40 nM and Vmax 211, InsP6
Km 0.3 nM and Vmax 12. With the tetrakisphosphate as substrate the
pentakis- and hexakisphosphate are competitive inhibitors, Ki 25 and
0.5 nM. The authors conclude IP5 and IP6 are the preferred
substrates in vivo. PMID 9923613 and 10087200 give the human enzyme
and its ER location.

Enzyme and form. The same luminal MINPP1 pool that l06_minpp1 uses
for IP5 and l10_minpp1 for IP6. Its third substrate is an optional
luminal Ins(1,3,4,5)P4 pulse, absent by default. How the
tetrakisphosphate reaches the lumen is unknown, so no transfer from
the cytosol is assumed, as in the two earlier modules.

What distinguishes the changed form. The released phosphate joins
the luminal pool that G6PT exchanges for cytosolic glucose
6-phosphate in l06_minpp1. Luminal Ins(1,4,5)P3 is kept apart from
cytosolic IP3. Receptor access from the lumen and export are
unknown, not zero, and are not modeled.

Supply 1 U luminal Ins(1,3,4,5)P4 and compare phosphate release and
G6P entry with 0, 0.05 and 1 U luminal IP5 or 0.005 U IP6. One ring
per IP4 or IP3 and one phosphate per event. Implemented from the
equations. No run has exercised this module.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_minpp1 import ip5, minpp1, pi
from runs.contributions.l10_minpp1 import ip6
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LuminalTetrakisphosphate(Component):
    source = (
        "PMID 1653239, rat liver enzyme, measured Km, Ki and Vmax "
        "ratios, borrowed across species. Assumed scale: 1 U of a "
        "luminal inositol phosphate pool stands for 100 nM, so Km is "
        "1.3 U and the Ki values are 0.25 U for IP5 and 0.005 U for IP6. "
        "Limiting turnover 8/T per U enzyme. It keeps the measured "
        "twentyfold Vmax ratio to IP5 when the 1/(U T) dilute IP5 "
        "coefficient of l06_minpp1 is read as Vmax over a 0.4 U Km. "
        "That coefficient is illustrative, so the absolute rate is too. "
        "The enzyme is read and retained. The weaker reciprocal effect "
        "of the tetrakisphosphate on IP5 and IP6 hydrolysis is "
        "neglected and their rate laws are unchanged. Hepatocyte "
        "MINPP1, 5.36e4 copies per cell (PMID 35579278) and 42.5 and "
        "37.3 h half-lives (PMID 29449567), is not mapped to U or T. "
        "Turnover stays with l06_minpp1. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    penta: Stock = reads_amount(U)
    hexa: Stock = reads_amount(U)
    turnover = parameter(8 / T, nonnegative=True)
    km = parameter(1.3 * U, within=(0.001, 1000))
    penta_ki = parameter(0.25 * U, within=(0.001, 1000))
    hexa_ki = parameter(0.005 * U, within=(0.001, 1000))
    release = cycle(
        rate=turnover * enzyme * substrate
        / (km * (1 + penta / penta_ki + hexa / hexa_ki) + substrate),
        per_cycle=[move(1, substrate, product), form(1, phosphate)], publish_extent=True)


# ER prefix in the cytosol compartment follows l06_minpp1 and l10_adpgk.
ip4 = cell.stock(cytosol, "er_ins_1345_p4", U)
ip3 = cell.stock(cytosol, "er_ins_145_p3", U)
parts: tuple[Component, ...] = (
    LuminalTetrakisphosphate(enzyme=minpp1, substrate=ip4, product=ip3, phosphate=pi,
                             penta=ip5, hexa=ip6).named("l10_minpp1_ins1345p4_3_phosphatase"),
)
start: dict[Stock, Quantity] = {ip4: 0 * U, ip3: 0 * U}
