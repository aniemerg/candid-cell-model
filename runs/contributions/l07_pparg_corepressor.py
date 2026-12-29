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
Implemented, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_lipe import oleate
from runs.contributions.l04_pparg_rxra import dimer
from runs.contributions.l09_tbl1xr1 import adaptor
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


held = cell.stock(nucleus, "pparg2_rxra_ncor1", U)
# The pair and free NCOR1 keep their one policy each with their owners.
# The held pair is drawn only by its own release.
parts: tuple[Component, ...] = (
    CorepressorExchange(pair=dimer, corepressor=ncor, held=held, agonist=oleate,
                        exchanger=adaptor).named("l07_pparg2_rxra_ncor1_exchange"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
