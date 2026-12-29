"""Agonist frees NCOR1 from the PPARgamma2:RXRalpha pair.

R-HSA-9843117. The Reactome summation gathers in vitro and
two-hybrid work in which agonists abolish or reduce binding of
NCOR1 and NCOR2 to PPARG, mouse adipocyte ChIP with less NCOR1,
NCOR2 and HDAC3 on PPARG targets under agonist, and a requirement
for TBL1X and TBL1XR1 in the exchange. Its listed references (PMID
16314690, PMID 25305559, PMID 14657011) used synthetic agonists.
No rate or affinity is taken from them.

The pair of l04_pparg_rxra had no corepressor state. Add one: a
pair that holds one NCOR1 and cannot occupy the ELOVL3, ACSL1 or
LIPE elements. NCOR2, HDAC3 and DNA-bound repression are not
resolved. No endogenous PPARG agonist has a stock, so cytosolic
oleate stands in as a weak fatty acid ligand, read with an assumed
1 U midpoint and fast nuclear exchange. It is not consumed: bound
ligand is taken as negligible against the pool. The free TBL1X:
TBL1XR1 adaptor is read as the exchange factor. Ligand slows NCOR1
capture and, with adaptor, speeds release up to fivefold. Every
constant is assumed and replaceable.

The corepressor-held pair is the pool depleted on agonist. Released
NCOR1 returns to the one free pool, where it can mask SUMO1-PPARA,
hold the LXR-bound ABCA1 gene or be partitioned by SETD5. The freed
pair can load its promoters or separate. Compare lipolysis-derived
oleate low and high at matched PPARgamma2, RXRalpha and NCOR1.
Count one PPARgamma2, one RXRalpha and one NCOR1 per held pair.

R-HSA-9843118 adds the RXRalpha ligand. 9-cis-retinoic acid binds
the RXRalpha pocket in the heterodimer (PMID 10882139 structure
with a synthetic PPARG agonist, PMID 1309942 for the ligand). The
Reactome summation states that in vitro a ligand for either receptor
activates the pair and both together synergize, and lists DHA and
phytanic acid as other candidates, not included here. The 9-cis-
retinoate made by ALDH1A1 in l10_aldh1a1 had no user. One molecule
now binds a corepressor-held pair, with assumed 1/(U T) contact and
2 T residence and fast nuclear exchange. The liganded pair frees
NCOR1 faster: up to fivefold with adaptor alone, the same as the
PPARG agonist alone, and up to thirteenfold with both, more than
the sum, as an assumed form of the synergy. Ligand returns to the
free pool when NCOR1 leaves, since the free pair used by three
promoters carries no ligand state. That shortens ligand residence
and is replaceable. 9-cis-retinoate starts absent and is the
limiting partner unless 9-cis-retinal is supplied. Its clearance
is unknown, not zero. Add one ligand per liganded pair to the
count above. Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_lipe import oleate
from runs.contributions.l04_pparg_rxra import dimer
from runs.contributions.l09_tbl1xr1 import adaptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldh1a1 import cis_acid
from runs.contributions.l10_ppara import ncor
from runs.nuclear_inventory import cell, nucleus


class CorepressorExchange(Component):
    source = (
        "R-HSA-9843117 for direction. Assume 1/(U T) capture without ligand, 2 T "
        "basal residence, a 1 U agonist midpoint and a 1 U adaptor midpoint."
    )
    pair: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    agonist: Stock = reads_amount(U)
    exchanger: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    gain = parameter(4, nonnegative=True)
    midpoint = parameter(1 * U)
    hold = cycle(rate=capture * pair * corepressor * midpoint / (midpoint + agonist),
                 per_cycle=[spend(1, pair), spend(1, corepressor), form(1, held)])
    free = cycle(rate=release * held * (1 + gain * agonist / (midpoint + agonist)
                                        * exchanger / (1 * U + exchanger)),
                 per_cycle=[spend(1, held), form(1, pair), form(1, corepressor)], publish_extent=True)


class RxrLigandExchange(Component):
    source = (
        "R-HSA-9843118, PMID 10882139, PMID 1309942 for one 9-cis-retinoate per "
        "RXRalpha. Assume 1/(U T) contact, 2 T residence, and release gains of 4 "
        "with adaptor and 12 with adaptor and saturating PPARG agonist."
    )
    held: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    liganded: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    agonist: Stock = reads_amount(U)
    exchanger: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    gain = parameter(4, nonnegative=True)
    midpoint = parameter(1 * U)
    bind = cycle(rate=contact * held * ligand,
                 per_cycle=[spend(1, held), spend(1, ligand), form(1, liganded)], publish_extent=True)
    leave = cycle(rate=off * liganded,
                  per_cycle=[spend(1, liganded), form(1, held), form(1, ligand)])
    free = cycle(rate=release * liganded * (1 + gain * exchanger / (1 * U + exchanger)
                                            * (1 + 2 * agonist / (midpoint + agonist))),
                 per_cycle=[spend(1, liganded), form(1, pair), form(1, corepressor), form(1, ligand)],
                 publish_extent=True)


held, liganded = (cell.stock(nucleus, key, U) for key in ("pparg2_rxra_ncor1", "pparg2_rxra_9cra_ncor1"))
# The pair and free NCOR1 keep their one policy each with their owners.
# The held pair is drawn by its own release and by ligand binding, so it
# has its policy here. 9-cis-retinoate has this one user.
parts: tuple[Component, ...] = (
    CorepressorExchange(pair=dimer, corepressor=ncor, held=held, agonist=oleate,
                        exchanger=adaptor).named("l07_pparg2_rxra_ncor1_exchange"),
    Access(pool=held).named("l07_pparg2_rxra_ncor1_access"),
    RxrLigandExchange(held=held, ligand=cis_acid, liganded=liganded, pair=dimer, corepressor=ncor,
                      agonist=oleate, exchanger=adaptor).named("l07_pparg2_rxra_9cra_exchange"),
)
start: dict[Stock, Quantity] = {held: 0 * U, liganded: 0 * U}
