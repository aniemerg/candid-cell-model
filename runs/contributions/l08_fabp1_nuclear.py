"""FABP1 carries palmitate into the nucleoplasm and hands it to PPARalpha,
which lets the receptor drop NCOR1 (R-HSA-2026996, Reactome human
release 99, "FABP1 transports fatty acids into the nucleus").

The Reactome reaction is one translocation, FABP1:ligands of PPARA
[cytosol] -> [nucleoplasm] (R-HSA-2026985 -> R-HSA-2026984), with no
catalyst. Its reference is Wolfrum, Borrmann, Borchers, Spener 2001,
PNAS, PMID 11226238: L-FABP and PPARalpha colocalise in the nucleus of
mouse primary hepatocytes by laser-scanning microscopy, interact
directly by pull-down and co-immunoprecipitation, and -- the one human
and quantitative part -- PPARalpha transactivation in transiently and
stably transfected HepG2 cells correlates strictly with intracellular
L-FABP concentration across saturated, monounsaturated and
polyunsaturated fatty acids. The same work shows the FABP1-PPARalpha
contact does not require ligand, so the carrier can reach a receptor
that is still unliganded.

What changes over time. The cytosolic FABP1 cohort declared in
l08_fabp1 (apo, one and two palmitates) exchanges across the nuclear
envelope with three matching nucleoplasmic forms. In the nucleoplasm the
carrier unloads into a free palmitate pool, and that palmitate occupies
PPARalpha. Source and destination move oppositely in both currencies:
the cytosol loses loaded carrier and the palmitate on it, the
nucleoplasm gains both, and the emptied carrier runs the other way.

What uses the delivered cargo. Occupancy by the fatty acid is what lets
PPARalpha release its corepressor: NCoR interacts strongly with
PPARalpha and PPARalpha ligands suppress that interaction, reversing
NCoR repression of a PPARalpha:RXRA heterodimer on a PPRE in human
HEK293 cells (Dowell, Peterson, Yang, Dowell, Tsai, O'Malley, Mancini
1999, J Biol Chem, PMID 10336495). The release is conformational, not
competitive -- the same report finds the NCoR contact needs no part of
the ligand binding domain. A hepatic confirmation on a promoter this
cell already carries: a PPARalpha hinge variant that cannot release
NCoR on the HMGCS2 promoter in the presence of agonist loses HMGCS2
transactivation (PMID 18292238), the locus l04_hmgcs2_ppara builds.
So this module takes the repressed receptor of l10_ppara
(sumo1_ppara_ncor1), holds the ligand on it, and returns the receptor
to the SUMO1-marked pool with NCOR1 released.

What another component sees. l10_ppara counts receptor + marked as the
available receptor and scales PDK4 delivery by it, so converting
repressed into marked raises PDK4 supply and PDC phosphorylation
downstream. The NCOR1 freed goes back to the one shared corepressor
pool that l04_rbpj_ncor, l07_setd5, l07_nr1d1 and the other readers
compete for. On the other side, every carrier parked in the nucleus is
one withdrawn from the cytosolic buffer, so free cytosolic palmitate
left for ACSL1 and for backflux rises (l08_fabp1) and FABP1-mediated
delivery of oleate and palmitoyl-CoA to the ER face falls
(l08_fatp4, l08_fabp_acyl). The recycled carrier re-enters those
components as it returns.

Conditional on cell state rather than on a switch: nothing reaches the
receptor unless the cytosolic carrier is loaded, which depends on
PNPLA2 release and on competition with ACSL1 in l08_fabp1, and the
derepression rate is first order in nuclear FABP1-delivered ligand,
which is the dependence on intracellular L-FABP that Wolfrum measured.
PPARalpha induces FABP1 (l04_fabp1_ppara, which states that it delivers
no extra fatty acid), so this closes that loop from the other side.

Measured, borrowed and assumed. Nothing here is a measured rate.
Wolfrum is colocalisation plus a correlation, Dowell a suppressed
interaction; neither gives a constant, and no human nucleocytoplasmic
FABP1 permeability or partition was found. The passage constant is
therefore assumed, and set to the 0.5/T effective passage l08_fabp1
already uses for palmitate crossing, one shared value for all three
forms in both directions. It absorbs pore flux, any import or export
receptor, and any retention in either compartment -- with one constant
in both directions the carrier alone would simply equalise, and the net
inward traffic of fatty acid comes only from unloading and receptor
occupancy in the nucleoplasm. The nucleoplasmic binding and release
coefficients are borrowed unchanged from l08_fabp1's cytosolic
PalmitateBuffer (1/(U T) on-rate, 0.25/T and 0.5/T off-rates, the
second site twice as fast), which assumes the two sites behave the same
on either side of the envelope. The ligand-occupancy coefficients are
the cell's standard reader scales, 1/(U T) encounter and 0.5/T release,
as in l07_hmgn3; they absorb the real PPARalpha affinity for a
saturated C16 acid, which is weak next to a fibrate and is the reason
this route is written as occupancy rather than as a switch.

Zero starting amounts mean no FABP1 and no free fatty acid in the
nucleoplasm at the start of the pulse, not an unknown amount.

A stated gap, not a result: l10_ppara's available receptor is
receptor + marked, written before any ligand state existed, so the
receptor counts as available only after the ligand leaves again. Having
l10_ppara count the liganded form too would need it to import this
module, which would be a reciprocal import, so the correction belongs in
that owner's file. Until then a standing ligand pulse understates
availability by the amount held in palmitate_sumo1_ppara.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend,
)
from runs.contributions.l08_fabp1 import apo, double, single
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ppara import marked, ncor, repressed
from runs.nuclear_inventory import cell, nucleus


class NuclearPassage(Component):
    """One FABP1 form crossing the envelope, same constant each way.

    Mass is conserved: the protein and anything bound to it move
    together, so a loaded carrier carries its palmitate across.
    """

    source = (
        "PMID 11226238 shows nuclear L-FABP but no rate. Assume the "
        "0.5/T effective passage l08_fabp1 uses for palmitate, equal "
        "in both directions and for apo and loaded carrier."
    )
    cyt: Stock = reads_amount(U)
    nuc: Stock = reads_amount(U)
    passage = parameter(0.5 / T, nonnegative=True)
    enter = flow(source=cyt, target=nuc, rate=passage * cyt, publish_total=True)
    leave = flow(source=nuc, target=cyt, rate=passage * nuc, publish_total=True)


class NuclearUnloading(Component):
    """The same two-site cycle as l08_fabp1, run in the nucleoplasm."""

    source = (
        "Borrow l08_fabp1 PalmitateBuffer coefficients unchanged: "
        "1/(U T) association, 0.25/T first-site and 0.5/T second-site "
        "release. PDB-resolved human FABP1 holds two ligands "
        "(PMID 21757748, cited there). Assumes the sites behave the "
        "same in the nucleoplasm as in the cytosol."
    )
    free: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    first_off = parameter(0.25 / T, nonnegative=True)
    second_off = parameter(0.5 / T, nonnegative=True)
    bind_first = cycle(rate=association * free * apo,
                       per_cycle=[spend(1, free), spend(1, apo), form(1, single)])
    bind_second = cycle(rate=association * free * single,
                        per_cycle=[spend(1, free), spend(1, single), form(1, double)])
    release_second = cycle(rate=second_off * double,
                           per_cycle=[spend(1, double), form(1, single), form(1, free)],
                           publish_extent=True)
    release_first = cycle(rate=first_off * single,
                          per_cycle=[spend(1, single), form(1, apo), form(1, free)],
                          publish_extent=True)


class LigandRelief(Component):
    """Ligand occupancy releases NCOR1 from the repressed receptor.

    The receptor is conserved across repressed, liganded and marked,
    the corepressor is handed back to its shared pool, and the fatty
    acid is held rather than consumed -- it returns to the
    nucleoplasmic pool when it leaves the pocket.
    """

    source = (
        "PMID 10336495, human HEK293: NCoR binds PPARalpha strongly, "
        "PPARalpha ligands suppress the interaction and reverse NCoR "
        "repression of PPARalpha:RXRA on a PPRE, without the contact "
        "needing the ligand binding domain. PMID 18292238 confirms "
        "agonist-dependent NCoR release on the HMGCS2 promoter in "
        "hepatic cells. No rate is reported, so borrow the cell's "
        "reader scales, 1/(U T) encounter and 0.5/T release."
    )
    ligand: Stock = reads_amount(U)
    silenced: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    derepressed: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    relieve = cycle(
        rate=association * ligand * silenced,
        per_cycle=[spend(1, ligand), spend(1, silenced), form(1, occupied), form(1, corepressor)],
        publish_extent=True,
    )
    vacate = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, derepressed), form(1, ligand)],
        publish_extent=True,
    )


# Nucleoplasmic counterparts of the l08_fabp1 cytosolic cohort. The
# cytosolic names stay with their owner; these are separate pools on the
# nucleus subject, not second declarations of the same stock.
nuclear_apo = cell.stock(nucleus, "apo_fabp1", U)
nuclear_one = cell.stock(nucleus, "fabp1_one_palmitate", U)
nuclear_two = cell.stock(nucleus, "fabp1_two_palmitates", U)
nuclear_palmitate = cell.stock(nucleus, "free_palmitate", U)
occupied = cell.stock(nucleus, "palmitate_sumo1_ppara", U)

unloading = NuclearUnloading(free=nuclear_palmitate, apo=nuclear_apo,
                             single=nuclear_one, double=nuclear_two)
relief = LigandRelief(ligand=nuclear_palmitate, silenced=repressed, occupied=occupied,
                      corepressor=ncor, derepressed=marked)
parts: tuple[Component, ...] = (
    NuclearPassage(cyt=apo, nuc=nuclear_apo).named("l08_fabp1_apo_nuclear_passage"),
    NuclearPassage(cyt=single, nuc=nuclear_one).named("l08_fabp1_one_nuclear_passage"),
    NuclearPassage(cyt=double, nuc=nuclear_two).named("l08_fabp1_two_nuclear_passage"),
    unloading.named("l08_fabp1_nuclear_unloading"),
    relief.named("l08_ppara_ligand_relief"),
    Access(pool=nuclear_palmitate).named("l08_nuclear_palmitate_access"),
    Access(pool=nuclear_apo).named("l08_nuclear_apo_fabp1_access"),
    Access(pool=nuclear_one).named("l08_nuclear_fabp1_one_palmitate_access"),
    Access(pool=nuclear_two).named("l08_nuclear_fabp1_two_palmitates_access"),
    Access(pool=occupied).named("l08_palmitate_sumo1_ppara_access"),
)
# Compare PDK4 delivery, NCOR1 partition and ER-face acyl delivery at
# matched PNPLA2 palmitate release with the nuclear passage present and
# with it set to zero. Count FABP1 once across the six pools, palmitate
# once across free, carrier-bound and receptor-bound forms on both sides,
# and NCOR1 once across free and receptor-bound.
start: dict[Stock, Quantity] = {
    nuclear_apo: 0 * U, nuclear_one: 0 * U, nuclear_two: 0 * U,
    nuclear_palmitate: 0 * U, occupied: 0 * U,
}
