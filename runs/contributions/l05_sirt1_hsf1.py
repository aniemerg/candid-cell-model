"""R-HSA-3371518. SIRT1 binds HSF1 at the HSPA1A locus, so the
enzyme is held while it works, and AROS is the regulator of that
binding.

Westerheide et al., Science 323:1063 (2009), PMID 19229036, human
cells: SIRT1 prolongs HSF1 binding to the hsp70 promoter and keeps
HSF1 in a deacetylated, DNA-binding competent state, while SIRT1
depletion shortens it. Raynes and Westerheide, PLoS One 8:e54364
(2013), PMID 23349863, HeLa and HEK293: heat shock raises the
NAD+/NADH ratio and SIRT1 at the hsp70 promoter, and AROS and DBC1
change hsp70 transcription, HSF1 acetylation state and HSF1
recruitment there. The event gives RPS19BP1, AROS, the regulation
role on this binding step.

What the cell had: l04_hsf1_k80 erases the K80 acetyl of the
locus-associated HSF1 assembly by reading nuclear SIRT1 in its rate
and folding "rapid SIRT1 encounter and release into the nuclear H4
rate", so the complex this event names was absorbed and the enzyme
was never occupied. This file resolves it.

Limiting free partner: nuclear SIRT1, now held in the complex while
engaged rather than read from solution. Competing and downstream
reactions that see the change: H4K16 reopening (l07_sirt1) and the
clock, MITF and FOXO3 acetylation routes read the same pool, and
the CCAR2 restraint of l05_ccar2_sirt1 takes from it as well, so a
cell with many acetylated HSF1 assemblies holds SIRT1 away from all
of them. Downstream of the erasure itself the chain is unchanged:
the restored assembly drives the HSPA1A message of l03_hsbp1 and
then returns to l02_dnajb1. Nuclear NAD+ is spent one per erasure,
as in the lumped route, so this competes for the same cofactor the
H4K16 route and salvage share.

AROS: read as a regulator and retained, not consumed, raising the
rate at which SIRT1 engages the acetylated assembly up to a stated
maximum. That is the sign the 2013 paper reports for HSF1
recruitment and hsp70 transcription; the step it acts on is assigned
here to this binding event because that is the role the event gives
it. With AROS and CCAR2 both present the two modulators of that
paper now pull in opposite directions on one SIRT1 pool: compare
HSPA1A message and HSF1 K80 acetylation as each is varied.

Replacing the lumped route: set the activity of the hsf1_k80_erase
component in l04_hsf1_k80 to zero to leave only this resolved route,
as l12_ist1_spast asks for EnvelopeClosure.severing to be zeroed to
expose its resolved step. Left alone, both run and the default cell
is unchanged, since the resolved route adds no material and AROS
starts at zero, where it has no effect.

Absorbed or unresolved: one SIRT1 per assembly and one K80 acetyl
per trimer, the l04_hsf1_k80 convention. Acetylation of HSF1 by its
writer, the other reported SIRT1 contacts at the promoter and any
direct AROS contact with HSF1 are not modeled. The AROS enhancement
is an assumed saturable factor with an assumed maximum, replaceable;
no rate, affinity or copy number is taken from either study, and
neither SIRT1 nor RPS19BP1 appears in the hepatocyte abundance and
half-life tables read here. DNAJB1 is 3.03e5 copies per hepatocyte
(PMID 35579278, EV2 Tab3 row 3904), of record and already noted in
l07_dnajb1; it does not set the nuclear assembly here. Illustrative,
not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_hsf1_k80 import marked, restored
from runs.contributions.l07_sirt1 import acetyl_adpr, nad, nicotinamide, sirt1
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LocusDeacetylation(Component):
    source = (
        "PMID 19229036 for the SIRT1:HSF1 complex at the hsp70 "
        "promoter and PMID 23349863 for the AROS role. Assume one "
        "SIRT1 per acetylated assembly with the cell's standard "
        "1/(U T) encounter and 2 T residence. Catalysis from the "
        "bound state at 0.5/(U T) per NAD+ gives the same flux at "
        "unit enzyme and unit substrate as the lumped 0.5/(U² T) of "
        "l07_sirt1 H4K16Turnover, so the two routes agree where the "
        "lumped one applies. The AROS factor is assumed: at most a "
        "doubling of the engagement rate, half of it at 1 U AROS. "
        "One nicotinamide and one acetyl-ADP-ribose per erasure, "
        "water buffered."
    )
    regulator: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acetyl_product: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    boost = parameter(1.0, within=(0, 10))
    half = parameter(1 * U, within=(0.001, 1000))
    _enhancement = 1 + boost * regulator / (half + regulator)
    engage = cycle(rate=association * _enhancement * substrate * enzyme,
                   per_cycle=[spend(1, substrate), spend(1, enzyme), form(1, bound)],
                   publish_extent=True)
    leave = cycle(rate=release * bound,
                  per_cycle=[spend(1, bound), form(1, substrate), form(1, enzyme)])
    erase = cycle(rate=activity * bound * cofactor,
                  per_cycle=[spend(1, bound), spend(1, cofactor), form(1, product),
                             form(1, enzyme), form(1, released), form(1, acetyl_product)],
                  publish_extent=True)


regulator = cell.stock(nucleus, "free_rps19bp1", U)
bound = cell.stock(nucleus, "hspa1a_dnajb1_hspa8_hsf1_k80ac_sirt1", U)
parts: tuple[Component, ...] = (
    LocusDeacetylation(regulator=regulator, substrate=marked, enzyme=sirt1, bound=bound,
                       product=restored, cofactor=nad, released=nicotinamide,
                       acetyl_product=acetyl_adpr).named("l05_sirt1_hsf1_k80_erase"),
    # The acetylated assembly is now drawn by the lumped erase of
    # l04_hsf1_k80 and by engagement here; the complex by escape and
    # catalysis; nuclear SIRT1 by this route and by the CCAR2 restraint
    # of l05_ccar2_sirt1. One policy each, declared with the second
    # draw as in l12_ist1_spast. Nuclear NAD+ keeps the one policy of
    # l02_sirt2. AROS is read, never drawn.
    Access(pool=marked).named("l05_hsf1_k80ac_assembly_access"),
    Access(pool=bound).named("l05_sirt1_hsf1_complex_access"),
    Access(pool=sirt1).named("l05_nuclear_sirt1_access"),
    synthesis(regulator, 0 * U / T, source=(
        "Optional AROS supply, off by default, where the factor is one "
        "and the engagement rate is the unenhanced scale. No "
        "Translation makes it."
    )),
    degradation(regulator, 0.1 / T, source=(
        "Assume a 10 T lifetime for the free regulator, the cell's "
        "usual scale for a nuclear factor."
    )),
)
start: dict[Stock, Quantity] = {regulator: 0 * U, bound: 0 * U}
