"""Paired NOTCH1 coactivator complexes load the HES5 promoter.

Reactome R-HSA-4396379 (release 99, nucleoplasm): the NOTCH1
coactivator complex binds the HES5 promoter. Arnett et al. 2010 (Nat
Struct Mol Biol 17:1312, PMID 20972443): Notch transcription
complexes form dimers on paired head-to-head CSL sites, and
cooperative dimerization occurs on human and mouse Hes5 promoters,
where one of the two sites departs from the CSL consensus. The
abstract gives no affinity, cooperativity value or rate.

Already present. HES5 existed only as a supplied pool of preformed
dimers that occupy the HES1 promoter (l04_hes5). The MAML1 ternary
of l05_notch3 docks singly at NOTCH3, HES1 and HEY1. Nothing made
HES5.

Model. Because one site is weak, a HES5 promoter loads two MAML1
ternaries in one cooperative step and returns both on release. Bound
promoters template HES5 message, which decays and is translated by
the shared ribosomes. Two chains pair into one dimer of the existing
HES5 pool.

What changes. HES5 output rises with the square of free ternary, so
it responds more steeply to released NICD1 than the single-site
promoters, the promoter-organization effect the paper describes. New
HES5 dimers occupy HES1 promoter sites and remove template weight
there, opposing the direct MAML induction of HES1 and lowering HES1
chains and self-repression. Each loaded promoter withholds two
ternaries from NOTCH3, HES1, HEY1 and the CDK8 route. Count a loaded
promoter twice in NICD1, RBPJ and MAML1 totals.

Assumed. No singly bound state and no output from vacant promoters,
upper bounds on cooperativity and Notch dependence. Mixed dimers
with MAML2 or MAML3 ternaries and MAMLD1 are not resolved and are
unknown, not zero. Chain lifetime matches HES1 in l07_maml2. Silent
without released NICD1 and MAML1. No tested behavior is claimed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_hes5 as hes, l05_notch3 as n, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_gmnc_pair import GmncDimer
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PairedLoading(Component):
    source = (
        "R-HSA-4396379, PMID 20972443. Two ternaries per promoter, loaded "
        "together. Assume 1/(U² T), the single-site 1/(U T) contact "
        "extended to a second partner and absorbing identical-reactant "
        "multiplicity, with the usual 2 T residence."
    )
    ternary: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    load = cycle(
        rate=association * ternary * ternary * vacant,
        per_cycle=[spend(2, ternary), spend(1, vacant), form(1, loaded)], publish_extent=True,
    )
    unload = cycle(
        rate=release * loaded,
        per_cycle=[spend(1, loaded), form(2, ternary), form(1, vacant)],
    )


class HesFiveTemplate(MNTTemplate):
    source = (
        "PMID 20972443, direction only. Loaded promoters take the small "
        "Pol II completion share of l04_mnt. Assume rapid processing "
        "and export."
    )


class HesFivePair(GmncDimer):
    source = (
        "Q5TA89 forms dimers (l04_hes5). Borrow the l07_maml2 HES1 "
        "choice: 1/(U T) pairing and 2 T free dimer residence."
    )


vacant, loaded, chain = nuclear_states = tuple(cell.stock(nucleus, key, U) for key in (
    "hes5_paired_site_vacant", "hes5_two_nicd1_rbpj_maml1", "free_hes5_chain",
))
message, inactive, busy = cytosolic_states = tuple(cell.stock(cytosol, key, U) for key in (
    "hes5_mrna", "hes5_inactive_mrna", "hes5_ribosomes",
))
parts: tuple[Component, ...] = (
    PairedLoading(ternary=n.complexed, vacant=vacant, loaded=loaded).named("l04_hes5_paired_loading"),
    HesFiveTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                    available=loaded, message=message).named("l04_hes5_template"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04_hes5_decay"),
    # Translation is the one source of HES5 chains. Assume rapid nuclear arrival.
    tr.Translation(message=message, free=tr.free, engaged=busy, product=chain).named("l04_hes5_translation"),
    degradation(chain, 0.25 / T, source="Assume the 4 T free-chain lifetime l07_maml2 uses for HES1."),
    HesFivePair(chain=chain, pair=hes.free).named("l04_hes5_pairing"),
    # Pairing and loss both draw free chains, owned here. The ternary and
    # the dimer pool keep their policies in l05_notch3 and l04_hes5.
    RemodelerAccess(pool=chain).named("l04_free_hes5_chain_access"),
    # The paired site is drawn by the NICD1 loading above and by the
    # NOTCH2 loading in l07_hes5_nicd2, so its one policy sits here.
    RemodelerAccess(pool=vacant).named("l04_hes5_paired_site_access"),
)
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U, loaded: 0 * U, chain: 0 * U, message: 0 * U, inactive: 0 * U, busy: 0 * U,
}
