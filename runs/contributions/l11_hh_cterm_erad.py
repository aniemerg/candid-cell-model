"""The C-terminal Hedgehog fragment is handed to the ER lectins for ERAD.

R-HSA-5362409 (Reactome human release 99) is the state "C-terminal Hh
fragments:OS9/ERLEC1" in the ER lumen, in Hedgehog ligand biogenesis, with
DHH, IHH and SHH fragments, OS9 and ERLEC1 as participants. Its references
PMID 18711132, 21357747, 19346256, 23867461 and 23719536 come from the
packet. The one used here is PMID 21357747 (Chen, Tukachinsky, Huang, Jao,
Chu, Tang, Mueller, Schulman, Rapoport, Salic, J Cell Biol 2011
192:825-838): after Hedgehog autoprocessing the C-terminal fragment is
cleared from the ER by ERAD. That the lectins OS-9 and ERLEC1, also called
XTP3-B, are the receptors for this particular client is taken from the
Reactome state as annotation, not from a measurement read here.

What this connects. l02_dhh already splits the DHH precursor, consuming one
ER cholesterol to make the cholesteryl N fragment and releasing
dhh_cleaved_c, and then stops: the C fragment had no fate and accumulated
with nothing reading it. l02_os9 already runs both lectins, OS-9 sites and
XTP3-B sites, capturing trimmed glycoprotein clients and delivering them to
the shared presented pool of l09_erad, from which retrotranslocation, the
VCP motor and the proteasome follow. This module joins the two: the
released C fragment is captured by either lectin and delivered to that same
queue.

Which activity depends on the assembly. Clearance of the C fragment. Only
the lectin-bound fragment is delivered; free fragment is not presented, so
the assembly is the step that commits it, as it is for the glycoprotein
clients beside it.

How the limiting subunit affects it and the competing use. The limiting
component is lectin site supply. Both cohorts rest at 0.5 U in l02_os9, and
they are finite and shared: every site holding a Hedgehog fragment is a site
not holding a trimmed glycoprotein, and the reverse, so adding this client
slows the existing route in proportion. Past the lectins the fragment
competes again, for the dislocon and VCP and then for the shared proteasome
of l09_turnover. The ERLEC1 cohort gets its own allocation policy with this
change; OS-9 already had one, because l09_os9_nonglycan takes the same
sites.

Counts. One lectin site and one C fragment per bound state; delivery
returns the site and sends one fragment to the shared presented pool. The
cholesterol debit and the N fragment stay with l02_dhh, which counts them.

Suggested comparison, not run here: pulse the DHH precursor with cholesterol
supplied and follow C fragment clearance, trimmed glycoprotein delivery and
proteasome occupancy, with each lectin omitted in turn, the comparison
l02_os9 describes for its own tracer.

Values. Measured: hepatocyte OS9 at 4.54e+05 and ERLEC1 at 1.32e+05
copies/cell (PMID 35579278 EV2 Tab3 rows 5456 and 8056), whole-cell values
with no mapping to U. They are not applied here, but they are worth
recording: l02_os9 starts the two cohorts equal at 0.5 U while this dataset
puts OS-9 in about 3.4-fold excess, so a run that cares which lectin
dominates should revisit those starts with their owner. Borrowed: the whole
lectin capture law of l02_os9, 1/(U T) association at unit client and site,
equal capture rates at matched abundance and a 1 T delivery delay as in
l09_erad. Assumed: one fragment per site, with no stoichiometry reported;
the fragment is treated as a competent client of either lectin, following
the Reactome state, although PMID 21357747 establishes the ERAD route
rather than the receptor; the IHH and SHH fragments in the same state are
not built, because this cell declares only the DHH precursor, so they are
unknown here rather than zero; no residual activity, membrane association
or signalling role is assigned to the C fragment before its clearance, which
matches the l02_dhh note that it assigns none.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_dhh import detached
from runs.contributions.l02_os9 import LectinDelivery, os9, xtp3b
from runs.contributions.l09_erad import presented
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FragmentCapture(LectinDelivery):
    source = (
        "R-HSA-5362409 with PMID 21357747 for ERAD clearance of the "
        "C-terminal Hedgehog fragment. Keep the l02_os9 law: count "
        "available recognition sites before delivery to HRD1, equal "
        "capture at matched abundance, a 1 T delivery delay, and no "
        "long-term stabilization of the dislocon. The fragment is a "
        "client of either lectin, which the state asserts and no "
        "measurement read here distinguishes."
    )


on_os9, on_xtp3b = (cell.stock(cytosol, name, U) for name in (
    "er_os9_dhh_cleaved_c", "er_xtp3b_dhh_cleaved_c"))
parts: tuple[Component, ...] = (
    FragmentCapture(client=detached, free=os9, bound=on_os9,
                    target=presented).named("os9_hh_cterm_delivery"),
    FragmentCapture(client=detached, free=xtp3b, bound=on_xtp3b,
                    target=presented).named("xtp3b_hh_cterm_delivery"),
)
start: dict[Stock, Quantity] = {on_os9: 0 * U, on_xtp3b: 0 * U}
