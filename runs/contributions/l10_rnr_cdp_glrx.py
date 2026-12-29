"""R-HSA-111742. The glutaredoxin branch of RNR, reducing CDP to dCDP.

Every ribonucleotide reduction in this cell so far runs on thioredoxin:
ADP in l05_txnrd1, UDP in l10_rnr_udp, GDP in l05_rnr_gdp. This event is
the other reductant. Glutaredoxin takes its electrons from glutathione
rather than from TXNRD1, so the two branches meet only at NADPH, which
TXNRD1 (l05_txnrd1) and glutathione reductase (l06_gsr) both spend.
Opening the glutaredoxin branch therefore puts RNR's reducing demand on
the glutathione pool and, through GSR, back onto the same NADPH the
thioredoxin branch needs.

The substrate is CDP, which l10_rnr_udp set aside ("Restrict to low CDP")
when it took UDP. The enzyme form is the pyrimidine-selective pool that
module declares: ATP at the specificity site is what recruits sites into
it, so ATP remains the effector that gates this reduction, dATP still
switches the same sites off through l02_rrm1, and dGTP still pulls them
back to purine selectivity. Nothing here supplies or retires RNR sites;
that stays with l05_txnrd1 and the switching modules.

What another component sees: dCDP enters the pool CMPK1 (l10_cmpk1)
charges toward dCTP, which DCTD (l01_dctd) and the deoxycytidine arms
read; two glutathione leave the l06_cth pool per dCDP and arrive as one
GSSG for l06_gsr; and the NADPH that GSR spends to undo that is NADPH the
thioredoxin branch does not get.

Implemented and parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_glrx_nak import glrx
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l10_cmpk1 import dcdp
from runs.contributions.l10_rnr_udp import sites
from runs.contributions.l10_srd5a3 import cdp


class GlutaredoxinCoupledReduction(Component):
    source = (
        "Measured: Reactome R-HSA-111742, 'RNR (M1M2) reduces nucleotide "
        "diphosphates to deoxynucleotide diphosphates (glutaredoxin)', is "
        "the glutaredoxin-dependent counterpart of the thioredoxin reaction "
        "this cell already models, with class I RNR as catalyst (EC "
        "1.17.4.1). Pontarin et al. 2008 Proc Natl Acad Sci USA 105:17801 "
        "(PMID 18997010) established that ribonucleotide reduction is "
        "cytosolic in mammalian cells, which is the compartment used here. "
        "Eklund et al. 2001 Prog Biophys Mol Biol 77:177 (PMID 11796141), a "
        "structure and function review, and Zhou et al. 2005 Mol Cancer "
        "Ther 4:1830 (PMID 16373698), on the dityrosyl-diiron cofactor "
        "essential for human RNR, cover the catalytic machinery; the radical "
        "cofactor and its maintenance are folded into the active-site amount "
        "and are not modeled. "
        "Borrowed: the pyrimidine-selective site pool, its ATP recruitment, "
        "its dATP-off state and its 1/(U^2 T) dilute reduction coefficient, "
        "all from l10_rnr_udp, so this branch differs from the UDP branch "
        "only in substrate and reductant; the glutaredoxin pool from "
        "l02_glrx_nak; glutathione from l06_cth and GSSG from l06_gsr. "
        "Reichard et al. 2000 J Biol Chem 275:33021 (PMID 10884394) on "
        "cross-talk between allosteric effector sites in mouse RNR is the "
        "evidence behind that selection logic, and is borrowed from mouse, "
        "as l10_rnr_udp and l05_rnr_gdp already borrow it. "
        "Assumed: the glutaredoxin term and the kinetic order. Two "
        "glutathione are consumed per reduction and one GSSG is formed, "
        "which is the stoichiometry of the monothiol mechanism, but the "
        "rate is written first order in glutathione, since the "
        "rate-determining half is the single glutathionylation of "
        "glutaredoxin and the second glutathione resolves the mixed "
        "disulfide quickly. Glutaredoxin itself enters as a saturable "
        "multiplier with a 1 U midpoint, the same nondepleting effector "
        "scale l10_rnr_udp uses, and is retained: no measured Km for "
        "glutaredoxin with human RNR is transferred here, and the relative "
        "weight of the glutaredoxin and thioredoxin branches is therefore a "
        "placeholder rather than a measured partition. Water and protons "
        "implicit, as in the thioredoxin branches."
    )
    pyrimidine: Stock = reads_amount(U)
    mediator: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    thiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    reduce = cycle(
        rate=activity * pyrimidine * substrate * thiol * mediator / (midpoint + mediator),
        per_cycle=[move(1, substrate, product), spend(2, thiol), form(1, disulfide)],
        publish_extent=True,
    )


# No new stock, no new turnover and no new policy. Every pool here already
# carries one: the pyrimidine-selective sites in l10_rnr_udp, CDP in
# l10_ndpk_cdp, dCDP in l10_cmpk1 and glutathione in l06_oplah. GSSG is only
# formed. One cytidine stays on its ribose throughout and the two glutathione
# sulfurs arrive together as one disulfide, so neither is counted twice.
parts: tuple[Component, ...] = (
    GlutaredoxinCoupledReduction(pyrimidine=sites, mediator=glrx, substrate=cdp, product=dcdp,
                                 thiol=gsh, disulfide=gssg).named("l10_rnr_cdp_glutaredoxin"),
)
start: dict[Stock, Quantity] = {}
