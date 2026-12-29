"""R-HSA-9854405. Superoxide strips one iron from the aconitase cluster
and frataxin puts it back, both steps set by the citrate the enzyme is
working on.

Reactome takes ACO2:3Fe-4S plus 2 Iron:FXN in the mitochondrial matrix
to ACO2:4Fe-4S, apo FXN(81-210) and one free Fe2+, and says that
frataxin is an iron chaperone that partners ACO2 not only during Fe-S
maturation but also while repairing the inactivated [3Fe-4S]+ form,
donating one iron to restore the full [4Fe-4S](2+) cluster.

What was missing. l06_fdxr matures apo ACO2 into the active enzyme by
reductive fusion of two [2Fe-2S] units with FDX2 and the ISCA machinery,
and lets the active enzyme interconvert the matrix citrate of l03_pdk4
with the isocitrate IDH3 spends. The cell therefore had only an empty
and a complete aconitase, with no inactivated cluster between them, and
no repair route. The frataxin side was also one-sided: l03_fxn_iron
loads the mature monomer of l03_mpp_fxn with one matrix ferrous ion and
either gives it back or hands it to ferrochelatase in l03_fech_frataxin,
with cluster assembly in l01_niaufx and l03_fxn taking iron separately.
Aconitase repair is the second documented client of that loaded monomer.

What was measured. Bulteau et al. 2004 (Science 305:242-5, PMID
15247478) found that aconitase undergoes reversible, citrate-dependent
modulation of activity in response to pro-oxidants; that frataxin
interacts with aconitase in a citrate-dependent fashion; that it lowers
oxidant-induced inactivation; and that it converts the inactive
[3Fe-4S]1+ enzyme to the active [4Fe-4S]2+ form. Mansilla et al. 2023
(Free Radic Biol Med 197:71-84, PMID 36738801) studied redox-sensitive
human ACO2 and its interaction with frataxin in vitro and in silico. So
citrate gates both halves and is read, never consumed, by either: the
substrate the enzyme turns over also sets how readily it is taken apart
and put back together, which couples this repair cycle to the same
citrate and isocitrate pools IDH3 draws on.

Which pool is depleted and where the released material acts again.
Inactivation moves the active enzyme into the [3Fe-4S] state, so citrate
to isocitrate conversion in l06_fdxr falls and IDH3 sees less substrate
until frataxin repairs it. It spends one matrix superoxide and returns
one peroxide to the pools l03_sod2 owns and shares, so aconitase is a
second sink on the radical SOD2 dismutates, and it frees the labile iron
into the available ferrous pool of l01_niaufx, from which cluster
assembly, ferrochelatase and frataxin itself all draw under the one
share l03_fxn owns. Repair then takes a loaded ferrous frataxin monomer,
which l03_fech_frataxin also wants for heme insertion and which can
simply unload again, and returns the apo monomer of l03_mpp_fxn to be
reloaded. So one turn of this cycle moves an iron out to the matrix pool
and brings another in through the chaperone.

Counts. One aconitase per molecule across the active and [3Fe-4S]
states, one superoxide and one peroxide and one released ferrous ion per
inactivation, and one iron per repair, carried in and given up by one
frataxin monomer. Protons and water are buffered, as in l03_sod2.

Boundaries. The cell's frataxin monomer holds one iron in a single
effective site (l03_fxn_iron), so Reactome's two-iron FXN and the spare
ferrous ion it releases are not represented: one loaded monomer gives
one iron and leaves apo. Complete cluster loss from the [3Fe-4S] state
to the apo enzyme that l06_fdxr rematures is not modeled, so frataxin
repair is the only exit from the damaged state. The citrate-dependent
protection frataxin also provides against inactivation, as distinct from
repair after the fact, is not modeled.

Optional context. With the existing ACO2 cohort, raise matrix superoxide
and follow active and damaged aconitase, isocitrate left for IDH3,
matrix ferrous iron and loaded frataxin, with and without the frataxin
monomer. Then vary citrate at fixed superoxide to see both halves move
together. Implemented from the equations and parse-checked only. No run
has exercised this module.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l01_niaufx import iron
from runs.contributions.l03_fxn_iron import occupied as ferrous_fxn
from runs.contributions.l03_mpp_fxn import mature as apo_fxn
from runs.contributions.l03_pdk4 import citrate
from runs.contributions.l03_sod2 import peroxide, radical
from runs.contributions.l06_fdxr import holo as active_aco2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ClusterOxidation(Component):
    source = (
        "R-HSA-9854405 upstream state ACO2:3Fe-4S, ACO2 Q99798. "
        "Measured, PMID 15247478: aconitase activity is reversibly "
        "modulated by pro-oxidants in a citrate-dependent way, and the "
        "inactive species is the [3Fe-4S]1+ enzyme. Measured, PMID "
        "36738801: human ACO2 is redox sensitive. Balance, not "
        "measurement: converting a [4Fe-4S]2+ cluster to [3Fe-4S]1+ "
        "takes one superoxide and releases the labile iron as one "
        "ferrous ion with one peroxide, which is why the superoxide is "
        "spent here and not merely read. Assumed: a 1/(U T) encounter at "
        "unit enzyme and unit radical, the cell's dilute default, since "
        "no second-order rate constant for the human enzyme is "
        "transferred from either paper; and a hyperbolic citrate term "
        "with the 1 U midpoint used for matrix metabolites elsewhere, "
        "carrying the measured direction of citrate dependence and not "
        "its magnitude. The midpoint is positive, so the divisor is never "
        "zero when citrate is exhausted. Not modeled: the aconitase "
        "hydroxyl-radical chemistry that follows iron release, and any "
        "protein damage beyond the cluster."
    )
    holo: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    oxidize = cycle(
        rate=activity * holo * radical * substrate / (midpoint + substrate),
        per_cycle=[move(1, holo, damaged), spend(1, radical), form(1, peroxide), form(1, metal)],
        publish_extent=True,
    )


class FrataxinIronDonation(Component):
    source = (
        "R-HSA-9854405, FXN Q16595 with ACO2 Q99798. Measured, PMID "
        "15247478: frataxin interacts with aconitase in a "
        "citrate-dependent fashion and converts the inactive [3Fe-4S]1+ "
        "enzyme to the active [4Fe-4S]2+ form, acting as an iron "
        "chaperone. Measured, PMID 36738801: the human ACO2-frataxin "
        "interaction is supported in vitro and in silico. Neither gives a "
        "transfer rate or an affinity usable here. Borrowed: the 1/(U T) "
        "encounter l03_fxn_iron uses for the same loaded monomer when it "
        "docks, so repair and the ferrochelatase route of "
        "l03_fech_frataxin compete on equal per-unit terms for it, and "
        "the 1 U citrate midpoint of the oxidation above. Assumed: one "
        "iron per repair from one loaded monomer, which then leaves apo "
        "and rejoins the mature pool, and no intermediate ACO2-FXN "
        "complex, since the contact and the transfer have no separate "
        "reported rates. What the single step absorbs: docking, iron "
        "transfer, cluster closure and release of the chaperone."
    )
    damaged: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    repair = cycle(
        rate=activity * damaged * loaded * substrate / (midpoint + substrate),
        per_cycle=[move(1, damaged, holo), move(1, loaded, apo)],
        publish_extent=True,
    )


# One new stock, declared and started here only: the inactivated
# [3Fe-4S] aconitase. Everything else is owned elsewhere: the active
# enzyme by l06_fdxr, matrix superoxide and peroxide by l03_sod2 with its
# own policies, the available ferrous pool by l01_niaufx under the
# l03_fxn share, the loaded and apo frataxin monomers by l03_fxn_iron and
# l03_mpp_fxn with their own policies, and matrix citrate by l03_pdk4.
# The damaged state is spent only by the repair step, so it needs no
# policy of its own.
damaged = cell.stock(matrix, "aco2_three_fe_four_s", U)
parts: tuple[Component, ...] = (
    ClusterOxidation(holo=active_aco2, damaged=damaged, radical=radical, peroxide=peroxide,
                     metal=iron, substrate=citrate).named("l10b_aco2_cluster_oxidation"),
    FrataxinIronDonation(damaged=damaged, holo=active_aco2, loaded=ferrous_fxn, apo=apo_fxn,
                         substrate=citrate).named("l10b_fxn_aco2_iron_donation"),
)
# No inactivated aconitase before an oxidant pulse.
start: dict[Stock, Quantity] = {damaged: 0 * U}
