"""OSBP takes surface ABCA1 out of circulation, so cholesterol efflux
capacity falls as OSBP rises.

UniProtKB 2026_04 links OSBP P22059 to ABCA1 O95477, and the single
reference is unambiguous about the direction. PMID 18450749 (Bowden and
Ridgway, J Biol Chem 2008;283:18210-7; RNA interference in CHO cells and
in J774 macrophages) is titled "OSBP negatively regulates ABCA1 protein
stability": suppressing OSBP raised ABCA1 protein and cholesterol efflux
activity after induction with oxysterols or the synthetic LXR agonist
TO901317, and the same increase followed OSBP knockdown in macrophages.
So more OSBP means less ABCA1 protein, and the effect is on the protein,
not on its transcription.

Which stock moves, and which activity loses its supply. Surface ABCA1
moves out of the active pool. l09_abca1 holds `surface_active_abca1` and
runs the outward transfer of phosphatidylcholine from the inner to the
outer leaflet, one ATP per lipid; l11b_abca1_palmitoyl_tetramer now feeds
that pool from palmitoylated tetramers. This route moves units of it into
a committed, inactive state that is then cleared, so the transporter stops
working as soon as it is taken, and the activity that loses its supply is
the outward PC transfer. That reaches the leaflet balance ATP8B2,
ATP10A, ATP10D and ABCB4 all share, and through the outer leaflet it
reaches the scramblases and secreted PLA2. The surface pool already
carries its owner's `surface_abca1_access` policy for its existing draws,
and this adds one more under it.

Preserving the cargo, and accounting for the exchange. The transporter is
conserved through the move: one unit leaves the active pool and one
appears in the committed pool, which then leaves the cell's balance
through a first-order loss this file owns, so the two pools together are
the ABCA1 total. OSBP is read and returned, not consumed: PMID 18450749
is a knockdown study of an abundance effect, with no evidence that OSBP is
spent per molecule of ABCA1 retired, so it acts here as a saturable factor
on the rate. The amount read is `er_vapa_osbp`, the OSBP-containing
species this cell declares in l12_osbp, where OSBP sits at an ER contact
with VAP-A. That is a proxy and it under-counts: it is the engaged
fraction rather than total OSBP, and a cell with abundant free OSBP and
few contacts would show less effect here than the knockdown experiments
imply. No second OSBP protein pool is declared for this, because declaring
the same protein twice is worse than reading the one that exists.

Quantities. Measured in direction only: more ABCA1 protein and more efflux
on OSBP suppression (PMID 18450749). The paper gives fold changes in
protein and efflux in CHO and J774 cells, not a degradation rate, and the
hepatocyte OSBP total of 1.67e+05 copies per cell (PMID 35579278 EV2 Tab3
row 3791) is whole-cell with no contact-engaged fraction and no
copies-to-U mapping, so neither sets a value. Assumed: the 0.05/T
coefficient, chosen so that at saturating OSBP this route removes
transporter at the same rate as the 20 T baseline loss l09_abca1 assumes,
i.e. OSBP at most doubles ABCA1 turnover; the 1 U half-response, the
cell's permissive default; and the 1/T clearance of the committed form,
fast enough that it is a sink rather than a reservoir. All three are
replaceable, and the first is the one that sets how strong the effect is.
Limiting cases: the mechanism between OSBP and ABCA1 loss is not resolved
-- the paper does not identify the degradation route, so this is written
as commitment followed by clearance rather than as ubiquitination,
calpain cleavage or lysosomal delivery; the LXR induction the experiments
used is not coupled, so the transcriptional arm in l07_abca1_lxr_ligand
is untouched and this acts only on protein already at the surface; and
nothing here lets a committed transporter recover. Implemented without
execution on an illustrative U,T scale; silent without OSBP contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_abca1 import active as surface
from runs.contributions.l12_osbp import contact as osbp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class OsbpDestabilisation(Component):
    source = (
        "PMID 18450749: OSBP negatively regulates ABCA1 protein "
        "stability, with OSBP knockdown raising ABCA1 protein and "
        "cholesterol efflux in CHO cells and J774 macrophages. Written "
        "as commitment of surface transporter to an inactive state, "
        "since the paper does not identify the degradation route. OSBP "
        "is read and retained as a saturable factor with a 1 U "
        "half-response, not consumed: the evidence is an abundance "
        "effect, not a stoichiometric one. The 0.05/T coefficient is "
        "set so that saturating OSBP matches the 20 T baseline loss "
        "l09_abca1 assumes, so OSBP at most doubles ABCA1 turnover; no "
        "measured rate exists. The transporter is conserved across the "
        "move and leaves the balance only through the clearance below."
    )
    transporter: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    coefficient = parameter(0.05 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    commit = cycle(rate=coefficient * transporter * factor / (half + factor),
                   per_cycle=[move(1, transporter, committed)], publish_extent=True)


# One ABCA1 per committed unit, counted in the transporter total with the
# active surface pool of l09_abca1 until it is cleared.
committed = cell.stock(cytosol, "osbp_committed_abca1", U)
parts: tuple[Component, ...] = (
    OsbpDestabilisation(transporter=surface, factor=osbp,
                        committed=committed).named("l11b_osbp_abca1_commitment"),
    degradation(committed, 1 / T, source=(
        "Assume a 1 T clearance of the committed transporter, fast enough that "
        "it is a sink and not a reservoir. PMID 18450749 does not identify the "
        "degradation route or its rate, so no path is named and nothing "
        "recovers from this state.")),
)
start: dict[Stock, Quantity] = {committed: 0 * U}
