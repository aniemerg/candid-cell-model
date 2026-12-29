"""R-HSA-109291. What limits CD73 on the bath pyrimidines is the rest
of its substrate panel, and one member of that panel was missing.

The event's three substrates are already hydrolysed by the surface
sites of l10_nt5e, CMP and dTMP there and UMP in l05_ump_outside.
This file adds the entry's other listed substrate, which competes for
the same sites and leads somewhere new, and brings the midpoints of
all of them onto one measured panel.

UniProt P21589: CD73 hydrolyses nucleotide monophosphates with AMP
preferred, is a GPI-anchored homodimer of the cell membrane with a
zinc cofactor, and its listed substrates include IMP, UMP, GMP, CMP,
dAMP, dCMP, dTMP, NAD and NMN. Heuts et al., ChemBioChem 2012
(PMID 22997138), measured one matched Km panel on the human enzyme:
AMP 3.8, GMP 6.5, IMP 7.1, dTMP 8, UMP 31.6, CMP 56.4, dAMP 114 and
NMN 880 micromolar. So the bath pyrimidines of this event are the
weakest-binding of the nucleotides, ten to fifteen times weaker than
AMP, and any AMP or GMP in the bath takes the sites first.

Step added: bath NMN occupies a free CD73 site and is hydrolysed to
extracellular nicotinamide riboside and one bath phosphate, with the
measured 880 micromolar midpoint. Material competition: an occupied
site is one fewer for every branch of l10_nt5e and for the UMP
capture of l05_ump_outside, which is how this cell expresses
competition at the shared sites, following l05_ump_outside. Since
NMN binds some eighty times more weakly than AMP, it only matters at
a real NMN load, which is the point of putting the measured constant
in. Where the product goes next: the cell has a cytosolic
nicotinamide riboside pool (l03_nqo2) feeding NMRK2 (l10_nmrk2) and
on to NMN and NAD, so bath nicotinamide riboside is the precursor
that route would use; this cell has no riboside transporter yet, so
the product accumulates outside and the uptake step is left open, not
set to zero, as l06_spla2_pe left its lyso product.

Also corrected at their sources, from the same matched panel: l10_nt5e
set the IMP, GMP and CMP midpoints to the AMP value and said plainly
that it was assuming it "pending matched saturation curves", and
l05_ump_outside borrowed the same AMP midpoint for UMP. Those four
now carry their measured values, 7.1, 6.5, 56.4 and 31.6 micromolar,
under the 1 mM per U bath convention both files use. The AMP midpoint
itself is left at the 10.5 micromolar of PMID 34403084 that l10_nt5e
chose; the matched panel gives 3.8, so AMP's advantage over the
pyrimidines is if anything understated here.

Absorbed or unresolved: no kcat is reported for NMN, so its turnover
borrows the 1/T per site that l05_ump_outside uses, with equal
dissociation, and the relative activities l10_nt5e took from a
separate 1 mM panel are left alone. NAD, the entry's other listed
substrate, is not added. Zinc, water and protons are buffered and the
homodimer is counted as independent sites. The measured 2.4e5 NT5E
copies per hepatocyte (PMID 35579278, EV2 Tab3 row 3776) and the
84.3 and 87.6 hour half-lives (PMID 29449567, Data 2 row 3118) are
of record; they are not mapped to U or T and the 0.01 U site cohort
and 10 T shedding lifetime of l10_nt5e stand. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nt5e import active, phosphate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceMononucleotide(Component):
    source = (
        "UniProt P21589 lists NMN as a substrate; Heuts et al. 2012 "
        "(PMID 22997138) measured its Km at 880 micromolar in the same "
        "panel as the other nucleotides, giving a 0.88 U midpoint at "
        "the 1 mM per U bath convention of l10_nt5e. Borrow the "
        "l05_ump_outside site-capture form and its 1/T dissociation "
        "and turnover per site, so occupying a site withholds it from "
        "every other branch. Water and zinc buffered. One bath "
        "phosphate and one riboside per cleavage."
    )
    substrate: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    riboside: Stock = reads_amount(U)
    half = parameter(0.88 * U, within=(0.001, 1000))
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=(off + turnover) * free * substrate / half,
                 per_cycle=[spend(1, free), spend(1, substrate), form(1, held)],
                 publish_extent=True)
    release = cycle(rate=off * held,
                    per_cycle=[spend(1, held), form(1, free), form(1, substrate)],
                    publish_extent=True)
    cleave = cycle(rate=turnover * held,
                   per_cycle=[spend(1, held), form(1, free), form(1, pi), form(1, riboside)],
                   publish_extent=True)


nmn = cell.stock(cytosol, "nmn_outside", U)
riboside = cell.stock(cytosol, "nicotinamide_riboside_outside", U)
held = cell.stock(cytosol, "surface_nt5e_nmn", U)
parts: tuple[Component, ...] = (
    SurfaceMononucleotide(substrate=nmn, held=held, free=active, pi=phosphate,
                          riboside=riboside).named("l05_nt5e_nmn_hydrolysis"),
    # Release and cleavage both draw on the occupied site. The free
    # sites keep the one policy of l05_ump_outside, and bath phosphate
    # and the riboside are only formed here.
    Access(pool=held).named("l05_nt5e_nmn_access"),
)
start: dict[Stock, Quantity] = {nmn: 0 * U, riboside: 0 * U, held: 0 * U}
