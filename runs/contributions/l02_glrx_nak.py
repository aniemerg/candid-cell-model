"""P35754. GLRX removes glutathione from the Na,K pump beta1 subunit.

PMID 19542013 (Figtree 2009, rabbit ventricular myocytes, Xenopus
oocytes, pig kidney enzyme): beta1, not alpha1, is glutathionylated,
most likely at Cys46, after peroxynitrite, paraquat or angiotensin II
driven NADPH oxidase. The mark lowers pump turnover and alpha1/beta1
coimmunoprecipitation. Measured with pig kidney enzyme: about a
twofold slower rate-limiting E2 to E1 step. Glutaredoxin 1
coimmunoprecipitates with beta1 and in the pipette abolishes
paraquat-induced loss of pump current. Borrowed across species.

Physical step. The surface pump of l10_nak takes one glutathione
from cytosolic GSSG and releases one GSH. The marked pump keeps
transporting at half the reference gain. Active GLRX, retained,
returns the pump with one GSH spent and one GSSG formed, which
l06_gsr reduces with NADPH. Sodium and potassium separation, ATP use
and the GSSG load on glutathione reductase all respond. The model
has no voltage, so the membrane potential term stays a pump-flux
comparison.

Compare ion separation and pump ATP use during a cytosolic GSSG
pulse with GLRX at its default and at zero, at matched GSH. Without
GSSG nothing changes. The packet's hepatocyte abundance (3.66e5
copies per cell, median of 3, Niu et al. PMID 35579278) supports a
constitutive enzyme and is not converted to U. Implemented without
execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_nak as nak
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PumpThiolExchange(Component):
    source = (
        "PMID 19542013. Assumed forms and rates. Marking is written as "
        "exchange with GSSG at 0.5/(U T), an effective coefficient that "
        "absorbs oxidant-activated thiol routes such as peroxynitrite "
        "and NADPH oxidase products. Enzymatic removal at 1/(U2 T) "
        "collapses the GLRX mixed disulfide and its resolution by GSH "
        "into one step. Uncatalyzed reversal at 0.02/(U T) is assumed "
        "slow. One glutathione per pump. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    marking = parameter(0.5 / (U * T), nonnegative=True)
    removal = parameter(1 / (U * U * T), nonnegative=True)
    reversal = parameter(0.02 / (U * T), nonnegative=True)
    mark = cycle(rate=marking * pump * disulfide,
                 per_cycle=[move(1, pump, marked), spend(1, disulfide), form(1, thiol)],
                 publish_extent=True)
    restore = cycle(rate=removal * enzyme * marked * thiol,
                    per_cycle=[move(1, marked, pump), spend(1, thiol), form(1, disulfide)],
                    publish_extent=True)
    drift = cycle(rate=reversal * marked * thiol,
                  per_cycle=[move(1, marked, pump), spend(1, thiol), form(1, disulfide)])


class GlutathionylatedPump(nak.SodiumPotassiumPump):
    source = (
        "PMID 19542013, pig kidney enzyme: about twofold slower E2 to "
        "E1 transition. Borrow as half the l10_nak gain for the marked "
        "pump with unchanged 3 Na, 2 K and 1 ATP per cycle."
    )


glrx = cell.stock(cytosol, "active_glrx1", U)
marked = cell.stock(cytosol, "surface_atp1a1_atp1b1_ssg_fxyd6", U)
parts: tuple[Component, ...] = (
    synthesis(glrx, 0.05 * U / T, source="Assume effective supply balancing loss at 1 U active GLRX."),
    degradation(glrx, 0.05 / T, source="Assume a 20 T lifetime. No half-life supplied."),
    Access(pool=marked).named("l02b_glutathionylated_pump_access"),
    PumpThiolExchange(enzyme=glrx, pump=nak.active, marked=marked, thiol=gsh,
                      disulfide=gssg).named("l02b_pump_thiol_exchange"),
    GlutathionylatedPump(active=marked, na_i=nak.sodium_in, na_o=nak.sodium_out,
                         k_i=nak.potassium_in, k_o=nak.potassium_out, atp=nak.atp_c,
                         adp=nak.adp_c, pi=nak.phosphate_c,
                         gain=1.5 * 0.5).named("l02b_glutathionylated_pump"),
    degradation(marked, 0.1 / T, source="Borrow the 10 T residence of the unmarked pump."),
)
# Marked holds one pump and one glutathione. GSH + 2 GSSG + marks is
# conserved across exchange. The mark leaves with a retired pump.
start: dict[Stock, Quantity] = {glrx: 1 * U, marked: 0 * U}
