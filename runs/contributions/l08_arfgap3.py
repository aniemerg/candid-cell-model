"""ARFGAP3 works only on coatomer, so the coat it occupies is the cost.

R-HSA-6807875 lists ARFGAP1 (Q8N6T3) and ARFGAP3 (Q9NP61) together in
the nascent COPI complex with cargo, v-SNAREs and p24. The cell already
has ARFGAP1: l11_p24 owns the Golgi-active pool and uses it to uncoat
tethered carriers, l05_arfgap1_p24 restrains it with p24 cargo, and
l11_arl1 and l11_ap2_arf6 borrow it. ARFGAP3 is absent, and it is not a
copy of ARFGAP1: ARFGAP2 and ARFGAP3 are coat components whose GAP
activity on ARF1 requires coatomer, while ARFGAP1 senses membrane
curvature and acts without it (Weimer, Beck, Eckert, Reckmann,
Moelleken, Bruegger and Wieland, J Cell Biol 183:725-735, 2008, PMID
19015319, purified coatomer with recombinant GAPs and liposomes;
Kliouchnikov et al., Mol Biol Cell 2009; Frigerio et al., Traffic
2007). That difference is the mechanism modelled here,
and it is conditional in exactly the way the evidence supports: with no
free coat there is no ARFGAP3 activity at all.

What becomes limiting and what sees it. Each recruited ARFGAP3 holds one
unit of the shared COPI capacity declared in l11_copi, so cargo
packaging, p24 return and the ERGIC retrieval instances have less coat
to work with while the GAP sits on it. Its catalysis then spends
Golgi ARF1-GTP from l11_arf1, the same pool COPI packaging reads as its
recruitment term and that AP-1 and AP-4 draw on, so an ARFGAP3 load
lowers both the coat available and the ARF1 that would recruit it.
Phosphate goes to the cytosolic pool of l10_nak.

Scale is of record only: ARCN1 (delta-COP, P48444) is 4.77e+05 copies
per primary human hepatocyte and turns over with a 93.86 and 101.285 h
half-life (PMID 35579278 EV2 Tab3 row 4407; PMID 29449567 Data 2 row
293). Coat here is counted as reusable capacity units, not subunits, so
neither figure sets U or the coat lifetime, and ARFGAP3 itself was not
quantified in that table.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arf1 import active, inactive
from runs.contributions.l11_copi import free as capacity
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CoatDependentGap(Component):
    source = (
        "PMID 19015319 and Kliouchnikov et al. 2009: ARFGAP2 and ARFGAP3 "
        "need coatomer, and their activity on ARF1-GTP is stimulated "
        "many-fold by it, so the free form is given no activity here, a "
        "limiting case of a low basal rate rather than a measured zero. "
        "No association rate is published for either contact, so borrow "
        "the assumed 1/(U T) binding and 2 T residence that l05_arfgap1 "
        "and l11_arl1 use for the other GAP. One capacity unit per bound "
        "GAP: the coatomer to GAP stoichiometry in a nascent coat is not "
        "resolved, and one is the minimal reading. Catalysis borrows the "
        "0.5/(U T) coefficient of the l11_arf1 switch, giving a 2 T mean "
        "active duration per unit of bound GAP, and retains the GAP. "
        "Nucleotide exchange is not modelled, as in l11_arf1, so GDP-ARF1 "
        "accumulates and the ARF1 total is unchanged. Cargo, v-SNAREs and "
        "p24 in the same nascent complex are owned elsewhere and are not "
        "re-counted; water is buffered."
    )
    gap: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    recruit = cycle(
        rate=binding * gap * capacity,
        per_cycle=[spend(1, gap), spend(1, capacity), form(1, complexed)],
        publish_extent=True,
    )
    dissociate = cycle(
        rate=release * complexed,
        per_cycle=[spend(1, complexed), form(1, gap), form(1, capacity)],
    )
    hydrolyse = cycle(
        rate=activity * complexed * loaded,
        per_cycle=[spend(1, loaded), form(1, spent), form(1, pi)],
        publish_extent=True,
    )


gap = cell.stock(cytosol, "free_arfgap3", U)
complexed = cell.stock(cytosol, "copi_bound_arfgap3", U)
parts: tuple[Component, ...] = (
    CoatDependentGap(gap=gap, capacity=capacity, complexed=complexed, loaded=active,
                     spent=inactive, pi=phosphate_c).named("l08_arfgap3_coat_gap"),
    # No Translation exists for ARFGAP3, so one assumed rate absorbs
    # transcription, translation and Golgi recruitment, balancing the
    # loss below at the 0.5 U start. The loss borrows the pair of scales
    # l11_arf1 uses for its own GAP and is replaceable: ARFGAP3 is not in
    # the cited hepatocyte copy table and no human half-life was found.
    # The level is a measured ratio on a borrowed absolute scale: PMID
    # 19015319 quantified ArfGAP1 as the majority of the three COPI
    # ArfGAPs with ArfGAP3 about twofold lower, so the free pool starts
    # at half the 1 U of Golgi-active ARFGAP1 that l11_p24 starts with.
    synthesis(gap, 0.05 * U / T, source="Assumed supply balancing loss at the 0.5 U free ARFGAP3 start."),
    degradation(gap, 0.1 / T, source="Assume 10 T free lifetime, protected while on coat."),
)
# Accounting. ARFGAP3 is conserved over free, coat-bound and its loss,
# which reaches the free form only. COPI capacity is returned on
# dissociation, so the pool is conserved over free, loaded, inbound and
# the units held here. ARF1 totals are unchanged: GTP-bound becomes
# GDP-bound and one phosphate appears per hydrolysis.
# Illustrative comparison, not a prediction: with the COPI retrieval
# recognition of l11_copi switched on, vary free ARFGAP3 and read
# retrieved cargo, held capacity and ARF1-GTP together; the two effects
# of a rising GAP load, less coat and less ARF1-GTP, act in the same
# direction on packaging. Implemented without execution; no run has
# exercised this.
start: dict[Stock, Quantity] = {gap: 0.5 * U, complexed: 0 * U}

parts = (*parts, *shared_draws(gap))
