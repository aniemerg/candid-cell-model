"""PIK3R6 (p84) parks the PI3K-gamma dimer on PDE3B and RRAS-GTP holds
it at the membrane, so two other mechanisms see less of their input.

UniProt Q5UE93 (2026_04) states that PIK3R6 "Recruits of the PI3K gamma
complex to a PDE3B:RAPGEF3 signaling complex involved in angiogenesis;
signaling seems to involve RRAS" (PubMed:21393242, Wilson 2011 J Biol
Chem 286:16285, human arterial endothelial cells) and that the subunit
is "Translocated to the plasma membrane in a Ras-dependent manner"
(by similarity to mouse Q3U6Q4). The direct p84-PDE3B contact is
Palmer 2007 Circ Res 101:1 / PubMed:16476736, reference 1 of the entry.
This module follows the two held partners, not a new pathway title.

What changes over time: the free cytosolic p84-p110-gamma dimer is
drawn down into a PDE3B-scaffolded pool, and that pool takes one
membrane RRAS-GTP each to become the retained signalosome. Both steps
are reversible, so the held material comes back.

What another component sees, by stock rather than by note:

* runs.contributions.l06_pik3r6 owns the dimer. Its
  l06_pik3r6_beta_gamma_dock draws on the same free pool, so every
  dimer parked on PDE3B is a dimer that cannot dock free G-beta-gamma,
  and l06_pik3r6_pip3_synthesis falls with it. The free pool also
  carries that module's 0.1/T loss while the two complexes here do
  not, so recruitment lengthens the dimer's effective life, as the
  beta-gamma-docked state already does there.
* runs.contributions.l01_rras owns membrane RRAS-GTP. Its rras_pi3k
  EffectorBinding spends the same stock for class IA PI3K, and
  l06_shank3 sequesters it as well, so retention here competes with
  both. RRAS-GTP held in the signalosome is also out of reach of
  RasReset.reset (0.5/T hydrolysis acts on the free GTP form only),
  so retention delays the switch going off.
* PDE3B is read, never spent: runs.contributions.l01_pde3b keeps its
  cAMP and cGMP hydrolysis on the same molecules. Scaffolded PDE3B is
  still catalytic in the cited work, so removing it from that pool
  would be wrong. The cost is that platform occupancy is unresolved;
  the saturating scaffold term below absorbs competition between p84
  molecules for a limited number of platforms.
* PIP3 goes to the shared runs.contributions.l06_tek pool and PI(4,5)P2
  comes out of the shared runs.contributions.l05_bdkrb2 pool, so the
  downstream AKT and PH-domain readers respond.

Context condition: the cited complex is how cAMP reaches PI3K-gamma, so
catalysis here is gated on the shared cAMP pool (owner
runs.contributions.l06_adrb1). cAMP is read, not consumed; l01_pde3b
owns its hydrolysis. Endothelial setting in the source; nothing here is
conditional on an endothelial marker, which is a limitation.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pde3b import active as pde3b_active, marked as pde3b_ps295
from runs.contributions.l01_rras import active as rras_gtp
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l06_pik3r6 import free as gamma_dimer
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldRecruitment(Component):
    """p84 parks the dimer on a PDE3B platform. One dimer per platform."""

    source = (
        "UniProt Q5UE93 SUBUNIT and FUNCTION, 2026_04: PIK3R6 interacts "
        "with PDE3B and RAPGEF3 and recruits the PI3K gamma complex to "
        "that complex (PubMed:21393242, human arterial endothelial "
        "cells). The direct p84-PDE3B contact is PubMed:16476736. "
        "Measured: the interaction and its direction. Assumed: 1:1 "
        "stoichiometry, no affinity is taken from either paper. "
        "Borrowed: 1/(U T) capture and 2 T mean residence from the "
        "house contact scale in l02_nrxn2.TransContact and "
        "l12_pdgfra.EffectorBinding, the same scales l06_pik3r6 used "
        "for its beta-gamma dock. Assumed: a 1 U half-saturating "
        "platform abundance, so the scaffold enters as occupancy "
        "rather than as a spent site; what that absorbs is the "
        "unresolved number of p84 molecules per PDE3B platform and "
        "any RAPGEF3 requirement for the contact. Assumed: PDE3B "
        "pSer295 (the l01_pde3b insulin/AKT2 state) scaffolds as well "
        "as the basal form, since no evidence separates them."
    )
    dimer: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    scaffold_primed: Stock = reads_amount(U)
    parked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    platform_half = parameter(1 * U, within=(0.001, 1000))
    shedding = parameter(0.5 / T, nonnegative=True)
    _platforms = scaffold + scaffold_primed
    park = cycle(
        rate=capture * dimer * _platforms / (platform_half + _platforms),
        per_cycle=[spend(1, dimer), form(1, parked)],
        publish_extent=True,
    )
    shed = cycle(rate=shedding * parked, per_cycle=[spend(1, parked), form(1, dimer)])


class RasRetention(Component):
    """RRAS-GTP holds the scaffolded dimer at the membrane and is returned."""

    source = (
        "UniProt Q5UE93 SUBCELLULAR LOCATION, 2026_04: translocation "
        "to the plasma membrane is Ras-dependent (by similarity, mouse "
        "Q3U6Q4), and FUNCTION names RRAS in this complex "
        "(PubMed:21393242). Kurig 2009 Proc Natl Acad Sci 106:20312 "
        "(as recalled, see l06_pik3r6) found RAS indispensable for the "
        "p84 dimer specifically, which is why retention here is "
        "stoichiometric rather than a read-only term: one GTP-loaded "
        "RRAS is occupied per retained dimer and handed back on "
        "release. Assumed: 1:1 binding, the house 1/(U T) capture and "
        "0.5/T escape, and that the GTP stays loaded while held "
        "(no hydrolysis in the complex). This reconciles the two "
        "reported locations in the record, cytoplasmic PIK3R6 and "
        "cell-membrane RRAS: the free dimer is cytosolic and only the "
        "retained form is at the membrane face. As in l02_nrxn2 and "
        "l12_zdhhc19 the cytosol subject indexes the membrane face. "
        "Measured elsewhere, not used to set a rate: RRAS P10301 is "
        "2.65e5 total copies per primary human hepatocyte (Niu 2022, "
        "PMID 35579278, EV2 Tab3 row 3384) with 42.043 and 37.722 h "
        "half-lives in non-dividing hepatocytes (Mathieson 2018, PMID "
        "29449567, Data 2 row 4146). Neither is mapped to U or to T "
        "here, and l01_rras owns RRAS supply and loss (currently a "
        "closed pulse with no replenishment), so no second loss is "
        "added from this file."
    )
    parked: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    anchor = cycle(
        rate=capture * parked * switch,
        per_cycle=[spend(1, parked), spend(1, switch), form(1, retained)],
        publish_extent=True,
    )
    unanchor = cycle(
        rate=escape * retained,
        per_cycle=[spend(1, retained), form(1, parked), form(1, switch)],
    )


class GatedSignalosomeKinase(Component):
    """The retained complex makes PIP3, with cAMP setting how much."""

    source = (
        "PubMed:21393242 reports that through the PDE3B:RAPGEF3:p84 "
        "complex cAMP controls PI3K gamma activity and downstream "
        "endothelial adhesion, spreading and tube formation. Measured: "
        "the direction, that raising cAMP raises PI3K gamma output via "
        "this complex. Assumed: a saturating cAMP term with a 1 U "
        "half-scale, the house half-scale, and a 0.2 floor for "
        "cAMP-independent activity of the already RAS-retained "
        "complex; no fraction was measured, and the floor absorbs both "
        "G-beta-gamma input to the retained dimer and any basal "
        "activity. RAPGEF3/EPAC1 itself is not resolved as a stock, so "
        "the cAMP term stands in for its occupancy as well; l11_epac2 "
        "models the RAPGEF4 paralog and is not reused, since the cited "
        "complex is RAPGEF3. Borrowed: the 1/(U U T) class IB "
        "conversion scale of l06_pik3r6.GammaLipidKinase, itself from "
        "the class IA scale in l06_tek. One ATP per PIP3 with ADP "
        "returned (RHEA:33047), water and protons buffered. The "
        "complex is retained through every turnover."
    )
    retained: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    conversion = parameter(1 / (U * U * T), nonnegative=True)
    cyclic_half = parameter(1 * U, within=(0.001, 1000))
    floor = parameter(0.2, nonnegative=True)
    _gate = (floor + cyclic / cyclic_half) / (1 + cyclic / cyclic_half)
    signal = cycle(
        rate=conversion * retained * _gate * lipid * atp,
        per_cycle=[move(1, lipid, product), move(1, atp, adp)],
        publish_extent=True,
    )


# Owned here: the two complexes only. The dimer (l06_pik3r6), membrane
# RRAS-GTP (l01_rras), PDE3B (l01_pde3b), cAMP (l06_adrb1), the lipids
# (l05_bdkrb2, l06_tek) and ATP (l10_exchange) keep their owners,
# starting amounts and share policies. No synthesis or degradation is
# declared for either complex: l06_pik3r6 owns dimer loss and treats
# its bound form as protected, and nothing here replaces that.
parked = cell.stock(cytosol, "pde3b_p84_pi3kgamma", U)
retained = cell.stock(cytosol, "rras_gtp_pde3b_p84_pi3kgamma", U)
parts: tuple[Component, ...] = (
    ScaffoldRecruitment(dimer=gamma_dimer, scaffold=pde3b_active,
                        scaffold_primed=pde3b_ps295,
                        parked=parked).named("l02b_pik3r6_pde3b_recruitment"),
    RasRetention(parked=parked, switch=rras_gtp,
                 retained=retained).named("l02b_pik3r6_rras_retention"),
    GatedSignalosomeKinase(retained=retained, cyclic=camp, lipid=pip2, product=pip3,
                           atp=atp_c, adp=adp_c).named("l02b_pik3r6_signalosome_pip3"),
    # Two cycles here spend the parked pool (shedding and anchoring),
    # so it needs the finite proportional ceiling, declared once by its
    # owner. The retained pool is spent by one cycle only.
    Access(pool=parked).named("l02b_pik3r6_parked_dimer_access"),
)
# Both complexes start absent: zero is a stated starting condition, not
# an unknown. They fill only when l06_pik3r6 supplies free dimer and
# l01_rras or l12_zdhhc19 supplies membrane RRAS-GTP, which is the
# conditional part of this mechanism. Suggested comparison, once runs
# are enabled again: at equal dimer and RRAS-GTP pulses, vary cAMP and
# read PIP3 against the beta-gamma-docked dimer and the class IA
# RRAS-GTP occupancy that this module competes with.
start: dict[Stock, Quantity] = {parked: 0 * U, retained: 0 * U}
