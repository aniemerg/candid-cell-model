"""MTMR8 takes the phosphate back off the loaded autophagic membrane.

Q96EF0, PMID 32915229 (Allen et al. 2020, J Cell Biol): a Drosophila screen
for phosphoinositide phosphatases that influence autophagy found dMtmr6, the
fly counterpart of the human MTMR6 subfamily, as a regulator of autophagic
flux, the family member MTMR8 has a similar function in higher animal cells,
and less dMtmr6 or MTMR8 gives autophagic vesicle accumulation and disturbed
endolysosomal homeostasis. The GO row gives regulation of macroautophagy for
MTMR8 from that study. UniProt gives it 3-phosphatase activity with
RHEA:39019 and the PI(3,5)P2 Km that l09_mtmr8 already records.

l09_pi3p makes PI3P from patch PI with VPS34 and l09_wipi2 moves it into the
loaded autophagic membrane, where nothing used it: the lipid only
accumulated. l09_mtmr8 holds a late-compartment MTMR8 cohort that strips the
D3 phosphate from PI3P on the SPG11 patch. Let it act on the loaded membrane
too, with the same law and competing for the same enzyme, returning the lipid
to the patch PI pool that VPS34 draws on and one phosphate to the cytosol.

So the autophagic lipid now has a documented consumer and a closed cycle, PI
comes back for new initiation instead of being locked in closed carriers, and
the SPG11 patch and this membrane compete for one phosphatase. Whether
stripping the lipid is what releases the vesicles is not resolved by the
paper, which shows a requirement and not a step, so no step is made to depend
on it here. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_mtmr8 import enzyme
from runs.contributions.l09_pi3p import incorporated, pi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c


class MembraneStrip(Component):
    source = (
        "PMID 32915229 for the requirement and the compartment, UniProt "
        "RHEA:39019 for the chemistry. No rate is reported for this pool. "
        "Reuse the l09_mtmr8 law and its assumed values: 1/T turnover at "
        "unit enzyme with a 1 U half-saturation scale, one D3 phosphate "
        "released per event and water buffered. The saturation term here "
        "counts only this substrate, so the two pools compete through the "
        "shared enzyme and not through one site, which overstates the "
        "capacity of a single enzyme molecule. Assume the cohort reaches "
        "the loaded membrane, which the paper supports only as a genetic "
        "requirement."
    )
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    strip = cycle(rate=turnover * enzyme * loaded / (half + loaded),
                  per_cycle=[spend(1, loaded), form(1, lipid), form(1, pi)],
                  publish_extent=True)


# Every stock belongs to another file: MTMR8 to l09_mtmr8, the loaded lipid
# and the patch PI to l09_pi3p and the phosphate to l10_nak. This change adds
# the reaction that joins them and declares nothing of its own.
parts: tuple[Component, ...] = (
    MembraneStrip(enzyme=enzyme, loaded=incorporated, lipid=pi,
                  pi=phosphate_c).named("l09_mtmr8_strips_loaded_pi3p"),
    Access(pool=incorporated).named("l09_loaded_membrane_pi3p_access"),
)
# One phosphoinositide head group per unit, conserved over patch PI, patch
# PI3P, the loaded patches and this membrane pool.
start: dict[Stock, Quantity] = {}
