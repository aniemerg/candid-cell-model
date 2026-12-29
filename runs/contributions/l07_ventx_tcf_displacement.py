"""VENTX pulls TCF7L2 out of its beta-catenin complex and frees the site.

R-HSA-8853965: VENTX disrupts binding of CTNNB1 (beta-catenin) to TCF4
or LEF1. Its reference is PMID 20028861, the same one behind the CCND1
repression already built in l07_ccnd1_ventx.

Measured. Gao 2010 (PMID 20028861, Cancer Res) describes VentX as a
lymphoid-enhancing factor and T-cell factor associated transcription
repressor and a putative tumour suppressor. Reactome reads the
disruption of the beta-catenin:TCF/LEF partnership as its own event,
and that is the step built here. No affinity, exchange rate or
stoichiometry beyond association is reported.

Why this file exists beside l07_ccnd1_ventx. That file noted the open
question explicitly: VENTX with TCF7L2 could silence a promoter by
taking the substrate, or it could displace a beta-catenin already
bound, and holding the substrate was chosen as the conservative
reading because no exchange was measured. Reactome asserts the
displacement as a separate reaction, so both routes now exist, with one
owner each: the occupancy route there and the exchange here. They share
the same VENTX:TCF7L2 product, which is declared once in
l07_ccnd1_ventx and only formed here.

Where it acts, and why only there. The one explicit TCF7L2:beta-catenin
complex in this cell is the occupied G2 enhancer of the L-cell
glucagon gene in l11_lcell_gcg, so the displacement is placed on it.
The MYC slot held by LEF1:CTNNB1 in l04_myc_lef1 and the RUNX3
complexes of l07_runx3_ccnd1 and l04_runx3_tcf7l1 are the same kind of
partnership and would be displaced by the same mechanism, but their
states carry extra partners and belong to their authors; extending the
reaction to them is a coordination, not a guess, and is left to them.
TCF4 and LEF1, which the event names alongside, have no separate pools
here, so TCF7L2 stands for the family, as it does elsewhere in this
cell.

Model. One VENTX takes the occupied enhancer, leaves with its TCF7L2
as the VENTX:TCF7L2 pair, returns beta-catenin to the free nuclear pool
of l09_kdm2a and returns the enhancer to its vacant state. Nothing is
created or destroyed: the site, the factor and the coactivator are each
accounted for, which is what makes this a displacement rather than a
second silencing. The reverse is not written as its own step because
the existing components already close the loop: the pair releases
TCF7L2 in l07_ccnd1_ventx, and the enhancer component of l11_lcell_gcg
reassembles the complex from free TCF7L2 and beta-catenin.

Rates, assumed. One VENTX per complex at 1/(U T), the encounter scale
this cell uses for nuclear contacts and the same value the VENTX
pairing and silencing steps use, so the two VENTX routes are compared
on one form. No exchange rate was reported, and nothing here
distinguishes a direct attack on the bound complex from a fast
dissociation that VENTX then traps; the single step absorbs both.

What becomes limiting and what sees it. Free VENTX is the input, and it
is now drawn three ways: pairing with free TCF7L2, this displacement
and its own loss, under the one policy in l07_ccnd1_ventx. Each
displacement takes one occupied G2 enhancer out of the glucagon
template, so the L-cell glucagon message falls and with it the
proglucagon chains entering the ER through the shared SEC61 sites of
l06_secretory and the GLP-1 route of l11_lcell_glp1. The beta-catenin
it releases returns to the pool that l09_kdm2a, l07_chd8 and the CCND1
and MYC promoters draw, so the same event that shuts one Wnt target
hands beta-catenin back to the others; whether total Wnt output rises
or falls is a result of the rates. And every TCF7L2 pulled into the
pair is one more repressor complex available to silence the acetylated
CCND1 promoter in l07_ccnd1_ventx, so the two routes reinforce.

Conditional on a context that supplies the repressor and the L-cell
enhancer: VENTX starts absent and the glucagon enhancer cohort is
optional, so nothing is displaced in the generic baseline. Compare a
VENTX pulse with none at matched TCF7L2 and beta-catenin, and follow
the occupied and vacant enhancer, the glucagon message and proglucagon
entry, free beta-catenin, and the VENTX:TCF7L2 pair with the CCND1
promoters it silences. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l07_ccnd1_ventx as repressor, l11_lcell_gcg as gene
from runs.contributions.l09_kdm2a import client as beta_catenin


class TcfDisplacement(Component):
    source = (
        "R-HSA-8853965 and PMID 20028861: VENTX disrupts the "
        "beta-catenin partnership with TCF/LEF. One VENTX per occupied "
        "complex, at the 1/(U T) encounter the other VENTX steps use. "
        "The site returns vacant, beta-catenin returns free and TCF7L2 "
        "leaves in the VENTX pair, so nothing is lost. No exchange rate "
        "was reported, and the one step absorbs both a direct attack and "
        "a fast dissociation that VENTX traps."
    )
    repressor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    displace = cycle(
        rate=exchange * repressor * occupied,
        per_cycle=[spend(1, repressor), spend(1, occupied), form(1, pair),
                   form(1, coactivator), form(1, vacant)],
        publish_extent=True,
    )


# No new stocks. VENTX and the VENTX:TCF7L2 pair are declared with their
# policies in l07_ccnd1_ventx, the occupied and vacant G2 enhancer in
# l11_lcell_gcg, where the policy for this second drawer of the occupied
# state was added, and free beta-catenin in l09_kdm2a. This step only
# forms the pair, the coactivator and the vacant site, so none of those
# gains a draw.
parts: tuple[Component, ...] = (
    TcfDisplacement(repressor=repressor.ventx, occupied=gene.engaged, pair=repressor.pair,
                    coactivator=beta_catenin, vacant=gene.vacant).named("l07_ventx_tcf7l2_displacement"),
)
start: dict[Stock, Quantity] = {}
