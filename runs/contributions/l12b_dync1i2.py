"""A DYNC1I2 intermediate-chain cohort competes for the same light-chain
dimers, and binds them in either order with a measured cooperativity.

Implemented and parse-checked only. Not exercised in a run: no step,
import or simulation of this module has been performed, so nothing here
is demonstrated behaviour.

Evidence
--------
Q13409 (UniProtKB 2026_04, DYNC1I2): a non-catalytic accessory subunit
of cytoplasmic dynein 1, cytoplasm and cytoskeleton, GO:0045503 enables
dynein light chain binding (IBA) and GO:0005813 located_in centrosome
(IDA, PMID 21399614). The light-chain binding term is the lead followed
here; the inferred-by-ancestor code carries no step, site or rate, so
the two primary studies below supply both.

PMID 11914076 (Makokha, Hare, Li, Hays, Barbar 2002, Biochemistry
41:4302-4311): in vitro affinity methods, limited proteolysis, mass
spectrometry and circular dichroism on the N-terminal domain of
Drosophila IC74, residues 1-289, with recombinant LC8 and Tctex-1.
Tctex-1 binds near K104/K105 and LC8 downstream of K130 - two distinct,
non-overlapping sites - and the disordered N-terminal domain gains
structure on light-chain binding, which the authors propose regulates
assembly of the complex.

PMID 19759397 (Hall, Karplus, Barbar 2009, J Biol Chem 284:33115-33121):
isothermal titration calorimetry and crystallography on a 60-residue IC
segment with the homodimeric light chains Tctex1 and LC8. Measured: a
50-fold affinity enhancement for binding of the second light chain in
the ternary complex. The assembled IC is an elongated polybivalent
duplex, so each dimeric light chain bridges two intermediate chains.

What is coded
-------------
l01_dync1i1 already assembles the paralogous DYNC1I1 cohort from the
same light-chain dimers, and says plainly that its single order -
Tctex dimer first, then Roadblock and LC8 - is illustrative. Human
cytoplasmic dynein 1 carries either intermediate chain, so this module
adds the DYNC1I2 cohort against that same finite inventory of Tctex,
LC8 and Roadblock dimers, with the same completed stoichiometry of two
intermediate chains and one dimer of each light chain, and completes
into the same l12_dync1h1 partners pool.

So the shared inventory is where the cargo enters and leaves: a DYNC1I2
set takes one dimer of each light chain out of the pools that
l01_dync1i1 draws for DYNC1I1, that l01_rab6b_dynlrb1 draws as Roadblock
for Rab6B carriers, and that l02_txndc17 cycles as reduced LC8. What
responds downstream is everything fed by l12_dync1h1 partners: completed
motors for the nuclear pore docking of l12_dctn1_pore and the BICD2
transport of l01_bicd2. What else is exchanged is the alternative
paralog: at fixed dimers, more DYNC1I2 means fewer DYNC1I1 sets.

Two steps here are distinct from the paralog's and come from the records
above. Either light chain can bridge first, since the sites do not
overlap (PMID 11914076), so two parallel routes converge on completion
rather than one assumed order; and the second light-chain step carries
the measured 50-fold cooperativity of PMID 19759397.

Approximations, stated
----------------------
Measured: the 50-fold enhancement, and the distinct Tctex-1 and LC8
sites. Borrowed: both come from Drosophila IC74 and, for the
cooperativity, from a 60-residue segment rather than the whole human
chain; the light-chain sites in the IC N-terminal region are conserved,
but no human DYNC1I2 number is available here.

Assumed: that the whole 50-fold affinity enhancement sits in
association. The enhancement is thermodynamic, and a share of it could
as well be a slower release; completion is modelled as irreversible
here, following l01_dync1i1, so there is no release step to carry it.
Splitting it between the two is the replacement, and would need a
measured off-rate.

Assumed: the base encounter rate of 1/(U U T) and the symmetry factor
for identical chains, both taken unchanged from l01_dync1i1 so the two
paralogs compete on equal terms and any difference in the comparison
comes from supply, not from an invented affinity difference.

Unknown, not zero: there is no DYNC1I2 by default. As with the heavy
chain and the light-chain dimers, this cohort is a supplied input and no
synthesis is declared for it, since adding translation for one subunit
of an assembly whose other subunits are all supplied would bias the
assembly rather than close it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_dync1i1 import lc8, roadblock, tctex
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dync1h1 import partners
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CooperativeChainSet(Component):
    source = (
        "PMID 11914076: Tctex-1 near K104/K105 and LC8 downstream of "
        "K130 on the IC N-terminal domain, two non-overlapping sites, so "
        "either dimer can bridge two chains first. PMID 19759397: 50-fold "
        "affinity enhancement for the second light chain, applied here to "
        "the completing step and assumed to sit entirely in association. "
        "Base rate and symmetry factor borrowed unchanged from "
        "l01_dync1i1. Roadblock has no site mapped in either record and "
        "is kept on the completing step, as in the paralog. The rate "
        "absorbs the ordered-to-disordered transition of the chain, "
        "which PMID 11914076 reports but does not time."
    )
    chain: Stock = reads_amount(U)
    tctex: Stock = reads_amount(U)
    lc8: Stock = reads_amount(U)
    roadblock: Stock = reads_amount(U)
    paired_t: Stock = reads_amount(U)
    paired_l: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    cooperativity = parameter(50, nonnegative=True)
    bridge_tctex = cycle(
        rate=rate * chain * chain * tctex / 2,
        per_cycle=[spend(2, chain), move(1, tctex, paired_t)],
    )
    bridge_lc8 = cycle(
        rate=rate * chain * chain * lc8 / 2,
        per_cycle=[spend(2, chain), move(1, lc8, paired_l)],
    )
    finish_from_tctex = cycle(
        rate=cooperativity * rate * paired_t * lc8 * roadblock,
        per_cycle=[move(1, paired_t, complete), spend(1, lc8), spend(1, roadblock)],
        publish_extent=True,
    )
    finish_from_lc8 = cycle(
        rate=cooperativity * rate * paired_l * tctex * roadblock,
        per_cycle=[move(1, paired_l, complete), spend(1, tctex), spend(1, roadblock)],
        publish_extent=True,
    )


chain = cell.stock(cytosol, "available_dync1i2", U)
paired_t = cell.stock(cytosol, "paired_dync1i2_tctex", U)
paired_l = cell.stock(cytosol, "paired_dync1i2_lc8", U)
# The three dimer pools keep their declarations, amounts and single
# policies in l01_dync1i1; this module only draws on them. The two
# bridging routes both draw the DYNC1I2 pool, so its policy sits here
# with its declaration.
parts: tuple[Component, ...] = (
    CooperativeChainSet(chain=chain, tctex=tctex, lc8=lc8, roadblock=roadblock,
                        paired_t=paired_t, paired_l=paired_l,
                        complete=partners).named("l12b_dync1i2_set"),
    Access(pool=chain).named("available_dync1i2_access"),
)
# Compare completed partners and the BICD2 and nuclear pore routes at
# equal heavy chains and dimers with DYNC1I1 alone against a split
# DYNC1I1/DYNC1I2 supply, and compare the two bridging routes at equal
# Tctex and LC8. Two chains and one dimer of each light chain leave the
# free pools per completed set, as in the paralog.
start: dict[Stock, Quantity] = {chain: 0 * U, paired_t: 0 * U, paired_l: 0 * U}
