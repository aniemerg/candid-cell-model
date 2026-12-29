"""MTMR12 can adapt MTMR2 as well as MTM1, so the two catalytic paralogs
compete for one inactive adapter.

R-HSA-6809705 (Reactome human release 99, in R-HSA-1660516 Synthesis of
PIPs at the early endosome membrane) is MTMR2 Q13614 with MTMR12 Q9C0I1 in
the cytosol. Both halves are here and they had never met. l11_mtmr12 holds
the free 3-PAP pool and pairs it with MTM1, and l11_mtmr2 holds endosomal
MTMR2 with its MTMR5 regulator, while l06b_mtmr2_sbf2 builds the 2:2
MTMR2:SBF2 tetramer. MTMR12 was MTM1's adapter only.

Account for both free and assembled participants. One MTMR12 and one
MTMR2 per heterodimer, taken from `free_mtmr12` and `endosomal_active_
mtmr2`, both of which already carry their owners' allocation policies --
the share inside AdapterPairing in l11_mtmr12 and `endosomal_mtmr2_access`
in l11_mtmr2 -- so no new policy belongs here. That makes two competitions
visible at once. MTMR12 now has two catalytic partners: every adapter in
an MTMR2 heterodimer is one the MTM1 pairing of l11_mtmr12 cannot use, so
adding MTMR2 lowers MTM1-dependent clearance of early endosomal PI3P and
leaves more of it for SARA, KIF16B and PIKfyve. And MTMR2 now has three
fates: free with MTMR5, in the SBF2 tetramer, or in this heterodimer. The
adapter is catalytically inactive, so what it does here is redistribute
where the catalytic subunit sits, which is the point of the complex.

How the assembly changes local activity. The heterodimer keeps MTMR2's
chemistry: it dephosphorylates the same two substrates the free enzyme
does in l11_mtmr2, the SPG11-associated PI3P patch of l09_spg11 and the
PI(3,5)P2 pool of l03_mtmr6, releasing
one phosphate and keeping the PI backbone, so PI5P availability to the
PI5P4Ks and SPG11 recruitment both respond to how much MTMR2 is adapted.
The per-enzyme turnover is deliberately unchanged, and the MTMR5 gain is
not applied to the adapted form: PMID 12847286 (Nandurkar et al., PNAS
2003;100:8660-5; endogenous protein from human platelets and K562 cells)
identified myotubularin as the catalytically active 3-phosphatase subunit
coprecipitating with 3-PAP and reports 3-PAP as catalytically inactive and
able to move the catalytic subunit off the plasma membrane -- a
localisation effect, not an activation. Equal turnover is therefore the
claim the evidence supports, and the net effect of adding MTMR12 is
redistribution plus the loss of the MTMR5 gain on the adapted fraction.

Evidence, and what is borrowed rather than measured. This is the weakest
link in the file and it is worth being plain about: PMID 12847286, the
entry's only reference, is about MTM1 and 3-PAP, not MTMR2 and 3-PAP. It
is the same result l11_mtmr12 already cites for the MTM1 heterodimer.
Reactome curates the MTMR2 pairing as well, and MTMR2 is MTM1's closest
catalytically active paralog with the same two substrates, which is the
basis for transferring it; no direct MTMR2:3-PAP coprecipitation is cited
here. So the existence of this heterodimer is borrowed by paralogy, and
its default supply is zero, which removes it. Borrowed quantities: the
1/(U T) association and 0.05/T dissociation of AdapterPairing in
l11_mtmr12, including its assumption that pairing protects both subunits
from retirement, so loss acts only on the free pools their owners keep;
and the 1/T turnover with 1 U effective substrate midpoints that
l11_mtmr2 borrows from MTM1, reused without the MTMR5 multipliers.
Assumed: 1:1 stoichiometry, which follows the native heterodimer
measurement PMID 1655747 gave for the MTM1 complex and which Reactome
also gives here; and that the adapted enzyme reaches the same substrate
pools as the free enzyme, since no distinct compartment is resolved for
it. Nothing retires the heterodimer, as in l11_mtmr12, so a run that
supplies the adapter without a sink will accumulate it. Implemented
without execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_mtmr6 import bis, five, plain
from runs.contributions.l09_spg11 import patch
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_mtmr12 import adapter
from runs.contributions.l11_mtmr2 import enzyme as mtmr2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SecondAdapterPairing(Component):
    source = (
        "R-HSA-6809705, one MTMR2 with one MTMR12. Borrow the "
        "association and dissociation of the MTM1 pairing in "
        "l11_mtmr12 -- 1/(U T) at unit pools and a 20 T mean residence "
        "-- and its assumption that pairing protects both subunits, so "
        "neither is retired while bound and the free-pool losses stay "
        "with their owners. The adapter pool keeps the single share "
        "declared inside AdapterPairing, so this component adds none. "
        "The pairing itself is transferred from the MTM1 result of "
        "PMID 12847286 by paralogy, as the Reactome entry does; no "
        "direct MTMR2:3-PAP measurement is cited."
    )
    catalytic: Stock = reads_amount(U)
    adapter: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(0.05 / T, nonnegative=True)
    bind = cycle(rate=association * catalytic * adapter,
                 per_cycle=[move(1, catalytic, paired), spend(1, adapter)])
    separate = cycle(rate=dissociation * paired,
                     per_cycle=[move(1, paired, catalytic), form(1, adapter)])


class AdaptedMyotubularin(Component):
    source = (
        "Q13614 RHEA:39019 on the same two substrates the free enzyme "
        "clears in l11_mtmr2, wired to the same pools: the PI3P patch to PI and PI(3,5)P2 to PI5P. Reuse "
        "its 1/T turnover and 1 U effective substrate midpoints, "
        "themselves borrowed from MTM1, and leave out the MTMR5 "
        "multipliers, which belong to the regulator and not to this "
        "adapter. PMID 12847286 reports 3-PAP as catalytically "
        "inactive and as relocating the catalytic subunit, which is a "
        "localisation effect rather than an activation, so equal "
        "per-enzyme turnover is what the evidence supports. One "
        "phosphate released per event, the PI backbone kept, water "
        "buffered. The adapted enzyme is assumed to reach the same "
        "substrate pools; no separate compartment is resolved for it."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    remaining: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    _rate = activity * enzyme / (midpoint + mono + pair)
    clear = cycle(rate=_rate * mono, per_cycle=[move(1, mono, product), form(1, pi)],
                  publish_extent=True)
    convert = cycle(rate=_rate * pair, per_cycle=[move(1, pair, remaining), form(1, pi)],
                    publish_extent=True)


# One MTMR2 and one MTMR12 per heterodimer, counted in both subunit totals.
paired = cell.stock(cytosol, "mtmr2_mtmr12_heterodimer", U)
parts: tuple[Component, ...] = (
    SecondAdapterPairing(catalytic=mtmr2, adapter=adapter,
                         paired=paired).named("l11b_mtmr2_mtmr12_pairing"),
    AdaptedMyotubularin(enzyme=paired, mono=patch, pair=bis, product=plain, remaining=five,
                        pi=phosphate_c).named("l11b_mtmr2_mtmr12_phosphatase"),
)
start: dict[Stock, Quantity] = {paired: 0 * U}
