"""Give Golgi NMNAT2 its catalytic metal from the cell's real magnesium
pool, instead of buffering it, and let the bound amount be counted.

R-HSA-197266 (Reactome human release 99, in R-HSA-196807 Nicotinate
metabolism) is NMNAT2 Q9BZQ4 with Mg2+ (ChEBI:18420) at the Golgi
membrane. l05_nmnat2 already runs the enzyme -- NMN plus ATP to NAD+ and
PPi, with the apparent Km values of 32 micromolar NMN and 204 micromolar
ATP from PMID 16118205 converted at its stated 1 U per 100 micromolar --
but its own note says "buffered Mg and H+", so the metal was assumed
present and in unlimited supply, as it is in most enzyme components in
this cell. This change resolves it for this one enzyme.

Does loading the cofactor change activity, and what is it coupled to.
Yes, and to a pool that exists. PMID 17402747 (Sorci, Cimadamore, Scotti,
Petrelli, Cappellacci, Franchetti, Orsomando and Magni, Biochemistry
2007;46:4912-22; initial-rate and product-inhibition kinetics of all three
recombinant human NMNAT isozymes) established distinctive metal ion
preferences for the three isozymes alongside their substrate
specificities, which is why the Reactome state names the metal explicitly
for the Golgi enzyme. Here the metal is drawn from `free_magnesium`, the
cytosolic pool that l07_slc41a1 declares and that its Na+/Mg2+ exchanger
spends on export, and one Mg2+ is held per loaded enzyme until it
dissociates. So the bound amount is counted in the magnesium balance and
is unavailable to the exchanger while held, and conversely a cell exporting
magnesium leaves less for the enzyme. That pool is also drawn on by the
SLC25A24 Mg-ATP import of l03_slc25a24, and it keeps the single
`cytosolic_magnesium_access` policy that module declares for it; no second
policy is added.

What the assembly does, and what another component sees. Only the loaded
enzyme catalyses: the GolgiNADSupply reaction of l05_nmnat2 now reads the
NMNAT2:Mg2+ pool rather than the bare enzyme, which is the one change this
makes outside its own file. With magnesium ample the loaded fraction is
most of the enzyme and NAD+ supply is close to what it was, so existing
comparisons are preserved; when magnesium falls, NAD+ supply to the
l06_ldh4 pool falls with it, and through that every reader of cytosolic
NAD+. PMID 17402747 adds one more thing worth recording beside that rate
law: NMNAT2 follows an ordered ternary-complex mechanism in which ATP
binds before NMN, so the independent-saturation product of two
Michaelis terms in l05_nmnat2 is an approximation of a compulsory-order
mechanism, not an independent-binding result. That approximation is left
in place, since correcting it would change the fitted Km values' meaning,
but it is now stated rather than implicit.

Quantities. Measured and recorded: PMID 17402747 establishes the metal
requirement and isozyme-specific metal preference; no magnesium
dissociation constant for NMNAT2 is taken from it here. Assumed: the 1 U
half-saturation for magnesium binding, the cell's permissive default
scale, and fast reversible exchange at 1/(U T) association with 1/T
release, so the loaded fraction is a fast equilibrium rather than a slow
commitment. Borrowed: nothing new; the catalytic turnover, both Km values
and the enzyme supply and loss stay with l05_nmnat2. Limiting cases, and
the one side effect to be aware of: retirement of the enzyme and the
MYCBP2-FBXO45-SKP1 ubiquitination of l09_fbxo45_nmnat2 both act on the
unloaded form, so while a fraction of the enzyme is metal-loaded its
effective turnover and ubiquitination slow in proportion. That is a
consequence of adding a state rather than a claim that bound magnesium
protects the enzyme; whoever next owns those modules can give the loaded
form its own loss or let the ligase read both forms. Magnesium is not
consumed by catalysis, only held, and protons stay buffered as before.
Implemented without execution on an illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_nmnat2 import active, loaded
from runs.contributions.l07_slc41a1 import mg_in


class MetalLoading(Component):
    source = (
        "R-HSA-197266 with PMID 17402747, which reports distinctive "
        "metal ion preferences for the three human NMNAT isozymes "
        "alongside their substrate specificities and ordered "
        "ternary-complex mechanisms. One Mg2+ per enzyme, bound "
        "reversibly and held, not consumed: catalysis returns the "
        "loaded enzyme intact. Assume a 1 U half-saturation, the "
        "permissive default scale of this cell, with 1/(U T) "
        "association and 1/T release so the partition is a fast "
        "equilibrium; no dissociation constant for NMNAT2 is "
        "available. The metal comes from the cytosolic free magnesium "
        "pool of l07_slc41a1, so what is bound here is not available "
        "to its Na+/Mg2+ exchanger."
    )
    enzyme: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    load = cycle(rate=association * enzyme * metal,
                 per_cycle=[move(1, enzyme, loaded), spend(1, metal)], publish_extent=True)
    unload = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, enzyme), form(1, metal)])


# One NMNAT2 and one Mg2+ per loaded unit, counted in the enzyme balance of
# l05_nmnat2 and in the cytosolic magnesium balance of l07_slc41a1. The state
# and its starting amount are declared with the enzyme in l05_nmnat2, whose
# catalysis reads it, so the two files do not import each other.
parts: tuple[Component, ...] = (
    MetalLoading(enzyme=active, metal=mg_in, loaded=loaded).named("l11b_nmnat2_metal_loading"),
)
start: dict[Stock, Quantity] = {}
