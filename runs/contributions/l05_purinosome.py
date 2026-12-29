"""R-HSA-73810. What limits FGAM + ATP to AIR is not only substrate:
the enzymes cluster, and this cell held them as free monomers.

The chemistry of the event is already in l12_pfas, whose RingFormation
closes the ring with the GART cyclase and one ATP. This file adds the
regulator the event's own first reference reports. An et al., Science
320:103 (2008), PMID 18388293, HeLa cells: the six enzymes of de novo
purine synthesis colocalize in cytoplasmic clusters, the authors name
that complex the purinosome, association and dissociation are
reversible and are changed by altering purine levels in the medium,
and they propose substrate channeling and flux regulation as its
function. The abstract reports no flux measurement and does not say
which direction of purine change assembles or disperses the cluster.

What this adds: one PFAS of l12_pfas and one GART of l05_shmt1 join
reversibly into a cluster that stands for the whole purinosome, and
the clustered pair carries both steps of RingFormation, FGAR to FGAM
to AIR, on the same intermediates and at the same material cost, with
a channeling factor on the rates. So enzymes drawn into clusters are
withdrawn from the free-monomer reactions and returned on dispersal,
and the fraction clustered sets how fast a supplied FGAR reaches AIR.

What limits the step and what the product meets next: free FGAR from
l06_mthfs and the formyl folate behind it, glutamine from l05_snat1
for the amidation, ATP, and now the assembly state of the two
enzymes. AIR is the product, taken up by no reaction in this cell yet;
that gap is unchanged here and is left open, not set to zero. GART is
shared with its own GAR synthetase step in l05_shmt1, so clustering
also withdraws GART from the step upstream of FGAR.

Conditionality and the assumed direction: dispersal is made sensitive
to the cytosolic IMP of l12_impdh1, the pathway's own end product and
the only purine level this cell carries, so a purine-replete cell
disperses clusters faster. That direction is assumed. The 2008
abstract establishes only that changing purine levels changes
clustering reversibly, so the sign is a choice; set the sensitivity to
zero to make dispersal purine-independent, or invert the factor to
test the other direction. Extracellular purine, the medium variable of
the experiment, has no pool in this cell.

Absorbed or unresolved: PPAT, the GART formyltransferase as a separate
body, PAICS, ADSL and ATIC are not in this cell, so a cluster of one
PFAS and one GART stands for the six-enzyme complex and the cluster
count is not a copy number. Channeling is an assumed twofold on both
rates, replaceable, and set to one it makes clustering purely
redistributive; the paper measures no rate. The reported sensitivity
to exogenous agents, microtubule dependence and any role of the
clustered state in later steps are left out. No abundance or half-life
estimate for either enzyme was supplied. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_shmt1 import gart
from runs.contributions.l05_snat1 import glutamine
from runs.contributions.l06_mthfs import fgar
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_impdh1 import imp
from runs.contributions.l12_pfas import RingFormation, air, fgam, pfas
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PurinosomeAssembly(Component):
    source = (
        "PMID 18388293 for reversible, purine-sensitive clustering. "
        "No affinity, rate or stoichiometry is reported in a form that "
        "maps to U. Assume one PFAS with one GART per cluster at the "
        "cell's standard 1/(U T) encounter, and a 2 T cluster lifetime "
        "at saturating IMP that lengthens to 4 T with no IMP, the "
        "assumed direction. Both enzymes are returned intact."
    )
    synthetase: Stock = reads_amount(U)
    cyclase: Stock = reads_amount(U)
    cluster: Stock = reads_amount(U)
    purine: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.5, within=(0, 1))
    half = parameter(1 * U, within=(0.001, 1000))
    _sensitivity = basal + (1 - basal) * purine / (half + purine)
    assemble = cycle(rate=assembly * synthetase * cyclase,
                     per_cycle=[spend(1, synthetase), spend(1, cyclase), form(1, cluster)],
                     publish_extent=True)
    disperse = cycle(rate=release * _sensitivity * cluster,
                     per_cycle=[spend(1, cluster), form(1, synthetase), form(1, cyclase)],
                     publish_extent=True)


class ClusteredRingFormation(RingFormation):
    source = (
        "The l12_pfas reaction carried by the clustered enzymes, same "
        "intermediates and same material cost: one glutamine amide, "
        "two ATP and two phosphate across the two steps. Channeling is "
        "an assumed twofold on both of that file's unit-input rates, "
        "its only difference from the free-monomer route. One cluster "
        "serves as both the synthetase and the cyclase."
    )
    amidation = parameter(2 / (U * U * U * T), nonnegative=True)
    closure = parameter(2 / (U * U * T), nonnegative=True)


cluster = cell.stock(cytosol, "purinosome_pfas_gart", U)
parts: tuple[Component, ...] = (
    PurinosomeAssembly(synthetase=pfas, cyclase=gart, cluster=cluster,
                       purine=imp).named("l05_purinosome_assembly"),
    ClusteredRingFormation(synthetase=cluster, cyclase=cluster, precursor=fgar, intermediate=fgam,
                           ring=air, gln=glutamine, glu=glutamate, atp=atp_c, adp=adp_c,
                           pi=phosphate_c).named("l05_purinosome_ring_formation"),
    # Each of these now has a second draw: the enzymes are clustered as
    # well as retired, FGAR is amidated by both routes, FGAM is closed
    # by both, and the cluster is dispersed as well as working. One
    # policy each, declared with the second draw as in l12_ist1_spast.
    # Glutamine, ATP and IMP keep their owners' policies.
    Access(pool=pfas).named("l05_active_pfas_access"),
    Access(pool=gart).named("l05_active_gart_access"),
    Access(pool=fgar).named("l05_formyl_gar_access"),
    Access(pool=fgam).named("l05_fgam_access"),
    Access(pool=cluster).named("l05_purinosome_access"),
)
start: dict[Stock, Quantity] = {cluster: 0 * U}
