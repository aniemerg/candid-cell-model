"""R-HSA-266328. CETP swaps HDL cholesteryl ester for triacylglycerol.

PMID 6619141 (Morton and Zilversmit 1983, purified human transfer
protein): triglyceride and cholesteryl ester compete for transfer,
and net transfer runs as a reciprocal exchange of the two with no
net movement of core lipid. PMID 2833496 (Swenson 1988): CETP
binds cholesteryl ester or triglyceride and carries it between
lipoproteins. PMID 17237796 (Qiu 2007): neutral lipids pass
through one tunnel in CETP. PMID 1900192 (Clay 1991, human plasma
with canine hepatic lipase): hepatic lipase hydrolyzes about half
of HDL triglyceride and removes triglyceride that HDL gained from
VLDL through CETP.

l10_cetp sends HDL cholesteryl oleate to LDL and leaves triglyceride
out. Add the heteroexchange. While CETP sits on HDL, one triolein
leaves the triglyceride-rich particle lipid of l02_lpl and enters
HDL, and one HDL cholesteryl oleate goes the other way. The source
and destination change in opposite directions one for one. LPL
draws the same outside triolein, so lipolysis and exchange compete
for it. The ester sent to triglyceride-rich particles is ester
that LDL transfer and SR-BI uptake no longer get.

The delivered triolein is used by hepatic lipase of l08_lipc. Free
and proteoglycan-held lipase cut HDL triolein to monoolein and two
oleates, which join the outside fatty acid that FATP4 takes up.
The lipase is retained. CETP is retained on its particle and its
docking stays in l10_cetp.

Loss of apoA-I from triglyceride-enriched HDL under hepatic lipase
is reported in PMID 1900192 and is not coded. Phosphatidylcholine
transfer by CETP is independent of this exchange and is left out.

Compare LDL-received ester, SR-BI ester uptake and LPL lipolysis
at equal HDL and CETP across outside triolein. HDL triolein starts
at zero. Ester received by triglyceride-rich particles is counted
cumulatively, as for LDL in l10_cetp. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_lpl import monoolein, triolein
from runs.contributions.l08_fatp4 import outside as fatty_outside
from runs.contributions.l08_lipc import docked as held_lipase, lipase as free_lipase
from runs.contributions.l10_cetp import bound as cetp_on_hdl, ester as hdl_ester
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoreLipidSwap(Component):
    source = (
        "PMID 6619141 for one-for-one reciprocal exchange. No rate "
        "is transferred. Borrow the l10_cetp form, 1/T per CETP on "
        "HDL with 1 U midpoints for the triolein offered and the "
        "ester given up. Triolein and cholesteryl oleate stand for "
        "the two lipid classes. Homoexchange leaves amounts unchanged "
        "and is not written."
    )
    carrier: Stock = reads_amount(U)
    offered: Stock = reads_amount(U)
    gained: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    swap = cycle(rate=turnover * carrier * offered / (half + offered) * ester / (half + ester),
                 per_cycle=[move(1, offered, gained), move(1, ester, returned)],
                 publish_extent=True)


class HdlLipolysis(Component):
    source = (
        "P11150 triacylglycerol lipase. PMID 1900192 for hydrolysis "
        "of HDL triglyceride, with canine enzyme on human plasma. "
        "No rate is transferred. Assume 1/T per lipase at saturating "
        "HDL triolein with a 1 U midpoint, half the LPL scale of "
        "l02_lpl, and equal activity of free and proteoglycan-held "
        "lipase. Two ester bonds are lumped as for LPL. Water and "
        "protons buffered. The enzyme is unchanged."
    )
    soluble: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    fatty: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    cut = cycle(rate=turnover * (soluble + anchored) * lipid / (half + lipid),
                per_cycle=[move(1, lipid, remaining), form(2, fatty)], publish_extent=True)


hdl_tag = cell.stock(cytosol, "hdl_triolein", U)
returned = cell.stock(cytosol, "triglyceride_rich_particle_received_cholesteryl_oleate", U)
parts: tuple[Component, ...] = (
    CoreLipidSwap(carrier=cetp_on_hdl, offered=triolein, gained=hdl_tag, ester=hdl_ester,
                  returned=returned).named("l08_cetp_tag_exchange"),
    HdlLipolysis(soluble=free_lipase, anchored=held_lipase, lipid=hdl_tag, remaining=monoolein,
                 fatty=fatty_outside).named("l08_lipc_hdl_tag_lipolysis"),
)
start: dict[Stock, Quantity] = {hdl_tag: 0 * U, returned: 0 * U}
