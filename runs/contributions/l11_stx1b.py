"""An STX1B cohort competes with STX1A for Munc18, VAMP2 and SNAP25.

CPX-26397 (Complex Portal, human, ECO:0005546, inferred) is the neuronal
SNARE complex in its STX1B form: one SNAP25 (P60880), one STX1B (P61266)
and one VAMP2 (P63027). Its references PMID 37848589, 29139159, 20798282
and 26635000 come from the packet and are read as data.

What the cell has. l11_zdhhc17 declares the terminal SNAP25, syntaxin-1 and
bundle pools and assembles them spontaneously, and l11_stx1a adds the
Munc18-1 templated route, stating its own choice plainly: it models the
neuronal syntaxin pool as STX1A. STX1B is the paralogue that choice leaves
out, and the Complex Portal lists it as a complex of its own. This module
adds it as an optional cohort of its own, in the way l11_mon1a adds MON1A
beside MON1B: same laws, separate supply.

Which component is limiting. Whichever of the shared partners runs out
first, and the point of the cohort is that it makes that question real.
Terminal Munc18-1 is taken from the pool l11_stx1a declares with its access
policy, and every STX1B template holds one until zippering. SNAP25 arrives
only after ZDHHC17 acylation in l11_zdhhc17, so the mature pool is small
and is what finishes a template. VAMP2 comes from the terminal pool whose
policy l01_syn1_anchor publishes, and the reserve there is held on actin.
STX1B itself rests at 0 U, so in the reference cell nothing is taken from
anyone.

What competing assembly draws from the same stock. The STX1A template of
l11_stx1a draws on the same Munc18-1, VAMP2 and SNAP25; the spontaneous
capture in l11_zdhhc17 draws on SNAP25 and VAMP2; the SNAP47 route of
l11_snap47 draws on VAMP2 and syntaxin-1. So supplying STX1B diverts
Munc18-1 and mature SNAP25 from the STX1A route, which is the comparison
this complex invites.

What the completed assembly does. It joins the terminal bundle pool of
l11_zdhhc17, which is what the downstream fusion and capture steps read, so
a bundle built on STX1B is counted and used like one built on STX1A. The
pool therefore holds bundles of either paralogue once this cohort is
supplied: the total of one syntaxin, one SNAP25 and one VAMP2 per bundle
stays exact, and the per-paralogue split is the published extent of these
cycles, as for the mixed clathrin lattice in l11_mixed_triskelion.

Suggested comparison, not run here: at fixed acylated SNAP25 and Munc18-1,
vary the STX1B cohort against the STX1A cohort and follow templates,
completed bundles and free Munc18-1.

Values. Measured: the 1:1:1 composition of CPX-26397, inferred evidence,
and the identity of P61266 as a distinct gene from STX1A. The packet's
references report that the two syntaxin-1 paralogues are not simply
interchangeable in mouse neurons; they are read as data here and no human
rate separates them, so this cohort borrows the STX1A laws unchanged and
the comparison is one of supply, not of kinetics. That is the main
replaceable approximation. Borrowed: the whole templating law of l11_stx1a,
1/(U U T) alignment at unit partners, 0.5/T escape and twice the capture
rate for prealigned zippering, with Munc18 released at zippering; a 20 T
free lifetime from ZDHHC17, the value l11_stx1a uses for free Munc18-1.
Assumed: one STX1B per template and per bundle; the cohort enters only
through the Munc18-1 template, because the spontaneous capture in
l11_zdhhc17 is wired to the STX1A pool and is not rewired here, so a
spontaneous STX1B route is unknown rather than excluded; no acylation,
palmitoylation or Munc13 difference between the paralogues is represented.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_stx1a import Templating, sm
from runs.contributions.l11_zdhhc17 import assembled, available, terminal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Stx1bTemplating(Templating):
    source = (
        "CPX-26397 with P61266. Keep the l11_stx1a laws for the STX1B "
        "paralogue: lumped Munc13-assisted opening and juxtaposition with "
        "VAMP2, reversible arrest until SNAP25 joins, Munc18 released at "
        "zippering, 1/(U U T) alignment, 0.5/T escape and 2/(U T) "
        "completion. No measurement separates the two paralogues in human "
        "cells, so only the supply differs."
    )


stx1b = cell.stock(cytosol, "terminal_stx1b", U)
template = cell.stock(cytosol, "munc18_1_stx1b_vamp2", U)
parts: tuple[Component, ...] = (
    Stx1bTemplating(sm=sm, stx=stx1b, vamp=terminal, template=template, snap=available,
                    bundle=assembled).named("l11_stx1b_templating"),
    # Escape and completion both draw on this template. The Munc18-1,
    # VAMP2, SNAP25 and bundle pools keep their own policies and owners.
    Access(pool=template).named("stx1b_template_access"),
    synthesis(stx1b, 0 * U / T, source="Optional neuronal STX1B cohort, as for MON1A in l11_mon1a."),
    degradation(stx1b, 0.05 / T, source="Assume 20 T free lifetime as for ZDHHC17."),
)
start: dict[Stock, Quantity] = {stx1b: 0 * U, template: 0 * U}

parts = (*parts, *shared_draws(stx1b))
