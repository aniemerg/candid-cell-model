"""PNPLA4 (GS2) empties the retinyl ester store back to retinol and palmitate.

R-HSA-8848355 (Reactome human release 99, "PNPLA4 hydrolyzes retinyl
palmitate", Triglyceride catabolism; event references PMID:17603008,
PMID:16741517 and PMID:19181555; catalyst group PNPLA4 P41247,
regulation by PLIN3 O60664; read as data from the queue packet).

What limits the step, and what the next stage sees. The cell already
builds this store and never drained it: `retinyl_ester` in the cytosol
is declared and filled by LRAT in runs.contributions.l11_rbp1
(RetinolHandoff), which esterifies CRBP1-bound retinol with an ER
phosphatidylcholine. Until now nothing spent it, so the retinoid pool
was a one-way sink. The hydrolase here is the first draw on it, and its
two products re-enter existing routes: `all_trans_retinol` (l11_rbp1) is
the pool apo-CRBP1 binds and from which LRAT re-esterifies, the RDH and
RETSAT branches oxidize or saturate, and `palmitate` (l05_pnpla2, which
ligates it to CoA with ATP) now gains a second source besides TAG
lipolysis. So the next stage sees retinoid returned to the handoff cycle
and one extra fatty acid competing for the acyl-CoA synthetase.

What limits it. Two things, and both are already contested. The store
itself is the substrate, so LRAT esterification and this hydrolysis set
the standing amount between them. The regulator is PLIN3/TIP47: the
Reactome event lists PLIN3 as regulation on this reaction, and the
droplet-protein interaction of the event's references motivates an
active PNPLA4:PLIN3 species rather than a free enzyme. The PLIN3 drawn
here comes from `released_tip47`, the pool l11_rhobtb3 owns (formed by
RhoBTB3 stripping, already carrying its one share policy) and which
l01_plin3 spends to coat droplets and l12_rab9a_tip47 spends to load
CI-MPR carriers. Every PLIN3 held in a hydrolase complex is PLIN3 not
coating a droplet, and it is returned on release, so the competition is
reversible and no TIP47 is destroyed here.

Enzyme abundance and what the effective numbers absorb. PNPLA4 has no
Translation in this cell, so its soluble cohort uses the shared
effective supply and first-order loss of runs.protein_turnover, as
runs.methylation does: 0.05 U/T against 0.05/T holds about 1 U of
soluble enzyme. That one number absorbs transcription, translation,
droplet targeting and any inactive fraction; it is the figure to replace
once a copy number for PNPLA4 in the relevant cell type is in hand (the
packet supplies none for P41247). The catalyst is retained by both
hydrolysis cycles.

PLIN3 loss is deliberately not added. The packet's non-dividing primary
human hepatocyte half-lives for PLIN3 (65.3 h and 62.5 h, Mathieson et
al., PMID:29449567, gene-level) are not converted to T here and no
PLIN3 degradation is introduced, because that loss already has an owner
elsewhere in the cell; hours are not equated with T and the existing
loss is not duplicated.

Measured, borrowed, assumed. Measured: nothing new; no kcat or Km for
human PNPLA4 on retinyl palmitate is applied. Borrowed: the unit-scale
turnover convention of the neighbouring lipid hydrolases (1/(U T) at
unit enzyme and unit substrate, as in l05_pnpla2 and l11_rbp1), and the
reversible 1:1 cofactor association form used throughout this cell.
Assumed: the association and release coefficients for PNPLA4:PLIN3, and
the split between the PLIN3-stimulated and basal channels. The basal
channel is kept at a fifth of the stimulated one rather than zero,
because the event annotates PLIN3 as regulation and not as a catalytic
subunit: an unknown residual is not the same as no activity. Water,
protons and the acyl acceptor are buffered. One retinyl palmitate gives
one retinol and one palmitate, with no positional isomers resolved and
no other retinyl ester species pooled in. This is an illustrative
branch, not a prediction of retinoid store turnover.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l05_pnpla2 import palmitate
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rbp1 import ester, retinol
from runs.contributions.l11_rhobtb3 import tip47
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CofactorBinding(Component):
    """Reversible PNPLA4:PLIN3 association on the droplet surface."""

    source = (
        "R-HSA-8848355 lists PLIN3 O60664 as regulation on this reaction; "
        "PMID 19181555 among its references motivates a droplet-protein "
        "partner for GS2. Assume one PLIN3 per enzyme, 1/(U T) association "
        "and 5 T complex residence, both assumed. PLIN3 is returned intact "
        "on release and is not degraded here."
    )
    enzyme: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    complex: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    engage = cycle(rate=association * enzyme * partner,
                   per_cycle=[spend(1, enzyme), spend(1, partner), form(1, complex)],
                   publish_extent=True)
    disengage = cycle(rate=release * complex,
                      per_cycle=[spend(1, complex), form(1, enzyme), form(1, partner)],
                      publish_extent=True)


class RetinylHydrolysis(Component):
    """Retinyl palmitate + H2O -> all-trans retinol + palmitate."""

    source = (
        "R-HSA-8848355 P41247 EC 3.1.1.- retinyl ester hydrolase. One ester "
        "in, one retinol and one palmitate out; the hydrolase is retained. "
        "Borrow the unit lipid-hydrolase scale of l05_pnpla2: 1 T per cycle "
        "at 1 U enzyme and 1 U ester. Water and protons buffered. No "
        "measured kcat or Km for the human enzyme is applied."
    )
    hydrolase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    turnover = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=turnover * hydrolase * substrate,
                per_cycle=[spend(1, substrate), form(1, alcohol), form(1, acid)],
                publish_extent=True)


# Declared here and nowhere else: the soluble PNPLA4 cohort and its
# complex with PLIN3. The ester, retinol, palmitate and released TIP47
# pools belong to l11_rbp1, l05_pnpla2 and l11_rhobtb3 and are only read,
# spent or filled here, under the share policies their owners declare.
enzyme = cell.stock(cytosol, "soluble_pnpla4", U)
held = cell.stock(cytosol, "pnpla4_plin3", U)

parts: tuple[Component, ...] = (
    CofactorBinding(enzyme=enzyme, partner=tip47,
                    complex=held).named("l05b_pnpla4_plin3_binding"),
    RetinylHydrolysis(hydrolase=held, substrate=ester, alcohol=retinol,
                      acid=palmitate).named("l05b_pnpla4_plin3_hydrolysis"),
    # The basal channel of the uncomplexed enzyme, at a fifth of the
    # stimulated turnover. PLIN3 is annotated as regulation, not as a
    # catalytic subunit, so free enzyme is not assumed inactive.
    RetinylHydrolysis(hydrolase=enzyme, substrate=ester, alcohol=retinol, acid=palmitate,
                      turnover=0.2 / (U * T)).named("l05b_pnpla4_basal_hydrolysis"),
    # Both pools are spent by more than one component here (association or
    # release, plus turnover), so each carries the one policy it needs,
    # in this file, where it is declared.
    Access(pool=enzyme).named("l05b_soluble_pnpla4_access"),
    Access(pool=held).named("l05b_pnpla4_plin3_access"),
    synthesis(enzyme, 0.05 * U / T,
              source="Effective supply with no Translation for P41247; holds about 1 U."),
    degradation(enzyme, 0.05 / T,
                source="Assume a 20 T soluble lifetime, as for the free PNPLA2 cohort."),
    degradation(held, 0.05 / T,
                source="Assume the bound enzyme turns over at the same rate; the PLIN3 "
                       "in a degraded complex is accounted as lost with it, not returned."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, held: 0 * U}
