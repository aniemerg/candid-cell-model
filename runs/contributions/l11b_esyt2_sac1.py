"""E-Syt2 junctions move ER SAC1 to the surface and open a trans route on PM PI4P.

UPF-A0FGR8-Q9NTJ5 asks which stock moves or binds when ESYT2 (A0FGR8,
cell membrane) and SACM1L (Q9NTJ5, ER membrane) act together, and which
local activity gains or loses its supply. The tether itself is already
in the cell (l11_esyt2 Apposition, one PI(4,5)P2 per effective contact)
and so is ER-resident SAC1 with its cis hydrolysis (l05_orp6) and its
COPII/COPI itinerary (l11_sacm1l). What is missing is the step the
source packet points at: the junction relocalizes the phosphatase.

Measured direction (Dickson, Jensen, Vivas, Kruse, Traynor-Kaplan and
Hille, J Cell Biol 2016, 213(1):33-48, PMID 27044890, tsA-201 cells at
room temperature with FRET and chemical PI4P/PI(4,5)P2 probes): ER-PM
junctions under E-Syt control bring ER-resident Sac1 into apposition
with the plasma membrane, and more junction area lowers surface PI4P
and, through it, PI(4,5)P2. Localization of each partner is from
UniProtKB 2026_04 Function/Subcellular location for A0FGR8 and Q9NTJ5.
Neither gives an in-cell turnover number, so the two coefficients below
are borrowed, not measured.

Contested, and deliberately replaceable: Zewe, Wills, Sangappa, Goulden
and Hammond (eLife 2018, 7:e35588, PMID 29461204) find SAC1 acting in
cis and PM PI4P turnover proceeding without ER SAC1 reaching across the
gap. l05_orp6 followed that reading and put SAC1 hydrolysis only on
er_pi4p. This module does not overturn that: the cis route is untouched
and the trans route is a separate, named parameter (`reach`) that can be
set to 0 to recover the cis-only cell. The junction pool is also the
only enzyme stock that can run the trans route, so with no E-Syt2
contact the whole effect is off.

What another component sees
- l05_orp6's cis hydrolysis on er_pi4p and l11_sacm1l's COPII export
  both read the same er_sac1 pool; recruitment withdraws protein from it
  for as long as junctions last, so those activities lose supply.
- pm_pi4p falls, so the PIP5K steps that feed PI(4,5)P2 (l11_ap2_pip5k,
  l06_dvl2) and the 5-phosphatases that read it (l10_synj1, l10_synj2)
  see less substrate. Because the E-Syt2 tether itself consumes a
  PI(4,5)P2 per contact (l11_esyt2), that is negative feedback on
  junction formation rather than a runaway.
- pm_pi (l11_scp2) and cytosolic phosphate (l10_nak) rise, which
  l06b_pip5k1ab_pi5p, l11_scp2's PI4KA step and l10_spla2_pi read.

Conservation. SAC1 protein is moved, never created or destroyed here:
recruitment is one `move` out of er_sac1 and release is the reverse.
l05_orp6 owns er_sac1's synthesis and degradation and keeps them; no
synthesis or degradation is added for the junction pool, which means
protein parked at a junction is briefly exempt from that first-order
loss. With a 1/T release coefficient the junction holds a small fraction
of the cohort, so the exemption is a bounded approximation rather than a
second lifetime. The lipid backbone is conserved as PI4P -> PI with one
phosphate to the cytosol, as in l05_orp6 and l06b_synj1_sac_domain.

Scale. SACM1L is 4.45e+05 copies/cell in primary human hepatocytes
(Niu et al. 2022, PMID 35579278, EV2 Tab3 row 9442, estimated median of
3; measured abundance, unknown active fraction and ER/Golgi split).
er_sac1 starts at 1 U in l05_orp6, so 1 U stands in for that order of
abundance; this module adds no starting amount for it. Hepatocyte
half-lives of 65.1/63.7 h for ESYT2 and 129.7/129.5 h for SACM1L
(Mathieson et al. 2018, PMID 29449567, Data 2 rows 1515 and 4192,
non-dividing cells, gene level) are recorded for context only and are
not mapped onto T or duplicated as a second loss term.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_orp6 import pm_pi4p, sac1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_esyt2 import tether
from runs.contributions.l11_scp2 import surface as pm_pi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionRecruitment(Component):
    """Reversible relocalization of ER SAC1 into an E-Syt2 ER-PM junction."""

    source = (
        "PMID 27044890: E-Syt-dependent ER-PM junctions present ER-resident "
        "Sac1 to the plasma membrane; junction density, not new protein, sets "
        "how much phosphatase is in reach. Association is borrowed from the "
        "tether kinetics already used for E-Syt2 in l11_esyt2 (1/(U T) "
        "apposition, 0.5/T escape) and assumes one effective SAC1 slot per "
        "contact with no cooperativity. The 1/T release coefficient is an "
        "assumed residence of 1 T, chosen so the junction holds a minority of "
        "the cohort; no measurement fixes it. Protein is moved, not made: "
        "l05_orp6 owns er_sac1's supply and loss and l11_sacm1l owns its "
        "COPII/COPI itinerary. er_sac1 already carries one proportional "
        "share policy (declared in l11_sacm1l's GolgiSac at 2/T, which by "
        "the one-owner rule would sit better in l05_orp6, its declaring "
        "file); this draw is governed by that policy and adds no second one."
    )
    free: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=association * free * contact,
                    per_cycle=[move(1, free, junction)], publish_extent=True)
    retreat = cycle(rate=release * junction,
                    per_cycle=[move(1, junction, free)], publish_extent=True)


class TransDephosphorylation(Component):
    """Junction-localized SAC1 acting on the opposing leaflet's PI4P."""

    source = (
        "PMID 27044890 measures the direction and the junction dependence: "
        "surface PI4P falls as E-Syt-dependent junctions form, and the ER "
        "phosphatase is the effector. No in-cell kcat is reported, so the "
        "turnover is borrowed from the same enzyme's cis step in l05_orp6 "
        "(2/(U T) on er_pi4p) and halved for the trans geometry, where only "
        "the fraction of the catalytic domain that reaches across the ~20 nm "
        "gap is productive. The saturating form with a 1 U half-occupancy "
        "follows l06b_synj1_sac_domain and keeps the rate finite at large "
        "substrate without dividing by a pool that can empty. `reach` is the "
        "replaceable parameter for the cis-only reading of PMID 29461204: at "
        "0 this component is silent and the cell is unchanged. The enzyme "
        "stock is read and retained; Mg and water are buffered and acyl "
        "species are lumped, as in l05_orp6 and l10_synj1. Substrate and "
        "product belong to other owners (pm_pi4p in l05_orp6, pm_pi in "
        "l11_scp2), each of which already carries its own share policy."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    reach = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    hydrolyze = cycle(
        rate=reach * enzyme * substrate / (half + substrate),
        per_cycle=[move(1, substrate, product), form(1, phosphate)],
        publish_extent=True,
    )


# One new stock, owned here: the junction-localized SAC1 cohort. It is a
# location, not a new cohort of protein, so it starts empty and fills only
# from er_sac1 while E-Syt2 contacts exist.
junction = cell.stock(cytosol, "esyt2_junction_sac1", U)

parts: tuple[Component, ...] = (
    JunctionRecruitment(free=sac1, contact=tether, junction=junction).named(
        "l11b_esyt2_sac1_recruitment"),
    TransDephosphorylation(enzyme=junction, substrate=pm_pi4p, product=pm_pi,
                           phosphate=phosphate_c).named("l11b_sac1_trans_pi4p"),
    Access(pool=junction).named("l11b_esyt2_junction_sac1_access"),
)
start: dict[Stock, Quantity] = {junction: 0 * U}
