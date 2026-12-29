"""Q9ULG6 CCPG1. An ER-phagy receptor that borrows FIP200 dimers.

Smith et al. 2018 (Dev Cell 44:217; human cell lines and mouse
pancreas): CCPG1 is induced by the unfolded protein response, sits in
the ER membrane, and its cytosolic region binds ATG8 proteins through
an LIR motif and, separately, FIP200 (RB1CC1) through FIR motifs. Both
contacts are needed for CCPG1-driven ER-phagy. GO:0061709 IMP
(PMID 31006538). The Rho-platform annotation of the function lead is
not modeled.

Recruited partner: a free FIP200 dimer, taken from the pool that the
ULK1-ATG13-FIP200-ATG101 assembly of l09_ulk draws on. Second step
affected: ULK complex assembly sees fewer dimers while CCPG1 holds
them. The loaded patch then commits one ER tubule patch from the pool
the RTN3L route uses (l09_rtn3), and the dimer is released at that
commitment. Release at commitment is assumed: FIP200 is not delivered
to the lysosome with the cargo, and the ATG8 contact is taken to hold
the fragment from then on. The fragment uses the shared LC3
lipidation, SNARE and lysosome capacity exactly as RTN3L fragments do.

Optional unfolded-protein-response cohort, empty by default. Compare
ULK assembly, RTN3L fragmentation and delivered ER patches at equal
tubule input across CCPG1. Illustrative, untested.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_phagophore as ph, l09_reformation as lys
from runs.contributions.l09_rtn3 import tubules
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ulk import dimer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReceptorLoading(Component):
    source = (
        "Q9ULG6, Dev Cell 44:217. No affinity is converted. Borrowed: "
        "the WIPI3 1/(U T) capture and 0.5/T release of a FIP200 "
        "dimer (l10_wipi3) and the RTN3L 1/(U T) fragmentation scale "
        "(l09_rtn3). One dimer per competent patch by normalization. "
        "The receptor stays with the fragment."
    )
    receptor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * receptor * partner,
                 per_cycle=[move(1, receptor, loaded), spend(1, partner)], publish_extent=True)
    leave = cycle(rate=off * loaded,
                  per_cycle=[move(1, loaded, receptor), form(1, partner)])
    commit = cycle(rate=recruitment * loaded * membrane,
                   per_cycle=[move(1, loaded, fragments), spend(1, membrane), form(1, partner)],
                   publish_extent=True)


receptor, loaded, fragments, closed, delivered = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_ccpg1_competent_patch", "er_ccpg1_fip200", "ccpg1_er_fragments",
        "closed_ccpg1_er_autophagosomes", "lysosome_delivered_ccpg1_er_patches",
    )
)
loading = ReceptorLoading(
    receptor=receptor, partner=dimer, loaded=loaded, membrane=tubules, fragments=fragments,
).named("l05b_ccpg1_fip200_loading")
expansion = ph.Expansion(catalyst=ph.active, cargo=fragments, charged=ph.charged,
                         lipid=ph.lipid, closed=closed).named("l05b_ccpg1_expansion")
fusion = ph.AutophagicDelivery(
    closed=closed, ready=ph.ready, cis=ph.cis, delivered=delivered, outer=ph.outer,
    available=lys.ready, spent=lys.spent,
).named("l05b_ccpg1_delivery")
parts: tuple[Component, ...] = (
    loading, expansion, fusion,
    synthesis(receptor, 0 * U / T, source="Optional induced CCPG1 input. No Translation makes it."),
    # Measured: 18.6 and 17.8 h half-life in non-dividing primary human
    # hepatocytes (PMID 29449567, Data 2, row 6821, gene-level). Hours are
    # not mapped to T, so the coefficient below is an assumed 20 T lifetime.
    degradation(receptor, 0.05 / T, source="Assumed 20 T lifetime of unloaded CCPG1. Not converted from hours."),
    Access(pool=receptor).named("l05b_ccpg1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
