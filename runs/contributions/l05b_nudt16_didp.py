"""NUDT16 also clears dIDP, the branch l04_nudt16 named and left out.

R-HSA-2509793 (Reactome human release 99, "NUDT16 hydrolyses dIDP to
dIMP", Phosphate bond hydrolysis by NUDT proteins; event references
PMID:17567574 and PMID:20385596; catalyst group NUDT16 Q96DE0; read as
data from the queue packet).

Why this is not a second copy of the IDP step. The existing module
runs.contributions.l04_nudt16 models the ribo substrate only and says so
in its own docstring: "The 0.088 micromolar value concerns dIDP,
excluded here." That excluded value is the measured one for this
reaction, from the same purified His-NUDT16 preparation (PMID 20385596,
37 C, pH 7.5, Mg present) that supplied the 0.062 micromolar IDP Km
already in use. Nothing new is declared here. The enzyme is the same
`active_nudt16` cohort l04_nudt16 owns, imported rather than
re-declared, so the two substrate branches compete for one enzyme pool
and its supply and loss keep their single owner there.

What limits the step, and what the next use sees. The substrate is
`didp`, declared by runs.contributions.l10_nme_ditp and held there in
exchange with dITP by nuclear NME1/2 (NuclearNmeExchange). Until now
that exchange was the only draw on dIDP, so dIDP could only move toward
dITP. This hydrolysis is the competing branch at that node: every dIDP
cut to dIMP is one that NME does not phosphorylate to dITP, and so one
that ITPA (l10_itpa, which owns both `ditp` and `dimp`) does not have to
clear afterwards. The product joins the same `dimp` pool ITPA fills,
which is already drawn on downstream toward deoxyinosine with release of
phosphate, so the material carries on rather than ending here. The
phosphate goes to the shared cytosolic `phosphate_c` of l10_nak.

Because dIDP now has two spenders, the one share policy it lacked is
added in its owner's file, l10_nme_ditp, beside the pool - not here.

Measured, borrowed, assumed. Measured: Km 0.088 micromolar for dIDP
(PMID 20385596, purified human His-NUDT16, conditions above). Borrowed
from l04_nudt16, for comparability across the two branches of one
enzyme: the illustrative 1 U = 1 micromolar mapping, so Km becomes
0.088 U; one substrate per active enzyme per T, with model T having no
seconds calibration; Mg, water and protons buffered; and the restriction
to the cytosol-accessible fraction of a predominantly nuclear protein.
Assumed: nothing beyond those borrowed conventions. One dIDP gives one
dIMP and one phosphate, with no ATP cost and no further nucleotide
source. This is an illustrative branch, not a prediction of deoxyinosine
nucleotide flux.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l10_nak as ions
from runs.contributions.l04_nudt16 import active
from runs.contributions.l10_itpa import dimp
from runs.contributions.l10_nme_ditp import didp


class DeoxyIDPHydrolysis(Component):
    """dIDP + H2O -> dIMP + orthophosphate, catalyst retained.

    The rate law repeats the Michaelis-Menten form of
    l04_nudt16.IDPHydrolysis rather than subclassing it, because `km`
    there is a fixed class attribute baked into that class's own cycle
    expression and cannot be given a different value per instance.
    """

    source = (
        "Q96DE0 R-HSA-2509793. PMID 20385596 purified human His-NUDT16, "
        "37 C, pH 7.5, Mg present: Km 0.088 micromolar for dIDP, measured, "
        "mapped at 1 U = 1 micromolar as in l04_nudt16. Turnover of one "
        "substrate per active enzyme per T borrowed from the IDP branch "
        "of the same enzyme; T is not calibrated in seconds."
    )
    enzyme: Stock = reads_amount(U)
    didp: Stock = reads_amount(U)
    dimp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = 0.088 * U
    recover = cycle(
        rate=turnover * enzyme * didp / (km + didp),
        per_cycle=[spend(1, didp), form(1, dimp), form(1, phosphate)],
        publish_extent=True,
    )


# No stock is declared in this file. The enzyme belongs to l04_nudt16,
# the substrate to l10_nme_ditp, the product to l10_itpa and the
# phosphate to l10_nak, each with its own starting amount and policy.
parts: tuple[Component, ...] = (
    DeoxyIDPHydrolysis(enzyme=active, didp=didp, dimp=dimp,
                       phosphate=ions.phosphate_c).named("l05b_nudt16_didp_hydrolysis"),
)
start: dict[Stock, Quantity] = {}
