"""Furin makes the mesothelin MUC16 site, then the site is spent on bonds.

Which binding site is limiting. The queue's lead for MSLN is the hedged
"Membrane-anchored forms may play a role in cellular adhesion", with a
cell-matrix adhesion term at IBA and an ER lumen term at TAS. Neither
edge carries a step, so the named partner was followed out of the entry
into the primary biochemistry, and the answer the primary work gives is
sharper than the lead: the adhesive site is a short piece of mesothelin
that does not exist until the precursor is cleaved.

* PMID 14676194 (Rump 2004 J Biol Chem, human ovarian carcinoma and
  transfected lines) is the mechanism paper: CA125/MUC16 binds
  mesothelin and that binding is what makes the two cell surfaces
  adhere to each other. Heterotypic, one partner per surface.
* PMID 22787150 (Ma, Tang, Esser, Pastan, Xia 2012 J Biol Chem) is the
  entry's second reference and gives the structure of the mesothelin
  fragment. It places the CA125/MUC16 contact on a 64-residue stretch
  at the N-terminus of the *mature* protein, overlapping the MORAb-009
  epitope. Only the structural fact is taken here; nothing about the
  antibody is modelled, and no therapeutic use is implied or encoded.
* PMID 17132170 (Gubbels 2006 Mol Cancer 5:50) measured the pair: the
  interaction is high affinity and depends on N-linked glycans on
  MUC16, apparent Kd 5-10 nM by a flow-cytometry binding assay on
  intact cells. This is the one number in the chain.

Mesothelin is made as a 71 kDa precursor, and a furin-type convertase
cuts it at Arg295 into the released 31 kDa megakaryocyte-potentiating
factor and the 40 kDa GPI-anchored form that stays on the surface. The
64-residue MUC16 contact is residues 296-359, i.e. the first turn of
the mature chain, so it is created by the cut. That is the limiting
subunit this question asks for, and it is limiting twice over: the site
has to be made by the convertase before any bond can form, and each
bond then holds one site out of circulation until it lets go.

What changes over time, and what another component sees:

* runs.contributions.l06_cdh1_cleavage owns golgi_furin, its 0.5 U
  start and the only ConvertaseAccess policy on it. The cleavage here
  reads that pool and retains the enzyme, exactly as the cadherin
  prodomain removal there does, so the two substrates do not compete
  for it materially in this cell and no second policy is added. What a
  run varies is the one convertase amount now feeding both routes: drop
  golgi_furin and both adhesion systems lose their mature form, the
  cadherin one by prodomain retention and this one by never exposing
  the MUC16 site. That is the shared quantity, and it is the reason
  this was worth building on the existing cell rather than beside it.
* Everything else here is declared and started in this file, and the
  apposed MUC16 site pool starts at zero. Nothing in the reference cell
  presents MUC16, so the bond, the sequestration and the release are
  all off by default and a run has to supply the contact. That is the
  conditional input: a mesothelial surface meeting a MUC16-bearing one.
  Zero here means "not presented in this cell", not "measured as none".

Deliberately not connected. The GPI anchor really is built from
phosphatidylinositol, so an honest surface-mesothelin account would
debit a lipid pool. surface_pi45p2 already has many spenders and no
allocation policy, and adding one more would change every consumer of
it at once; that retrofit is not this author's to make. The anchor is
therefore carried implicitly in the export step and no lipid is
debited. The same goes for the shedding loss below, which does not
return material to any extracellular pool.

Measured, borrowed and assumed, in that order:

* Measured: the 5-10 nM apparent Kd (Gubbels 2006), taken at the
  tighter end, and the N-glycan dependence behind it. Measured: the
  furin site at Arg295 and the 296-359 location of the contact.
* Borrowed: the 1/(U T) convertase activity and the 2/T access-limited
  precursor handling of l06_cdh1_cleavage, so the two furin substrates
  are cut on equal assumed terms and any difference between them comes
  from how much of each there is. Borrowed: the house 0.1/T loss for an
  unprotected surface protein, used by l02_ptprf for LAR.
* Assumed: the absolute on-rate. No kinetic trace for this pair was
  found, only the equilibrium constant, so the association activity is
  a placeholder and the measurement enters as the ratio
  off = on * kd. Replacing the on-rate rescales both directions and
  leaves the measured affinity intact, which is the point of writing it
  this way. The model's U carries no fixed concentration mapping, so kd
  is expressed on the scale the pools here are declared on: 5 nM is
  written as 0.005 U, i.e. 1 U read as the micromolar scale. A run that
  fixes U differently should rescale kd and nothing else.
* Assumed: one bond consumes one free surface mesothelin and one
  apposed site. What that absorbs is the real avidity of the contact,
  since MUC16 is a tandem-repeat mucin presenting many glycosylated
  repeats per molecule, so a one-to-one bond understates how many
  mesothelins one MUC16 can hold; the site pool is therefore counted in
  sites, not in MUC16 molecules.
* Assumed: effective synthesis of the precursor. No Translation in this
  cell makes MSLN, so runs.protein_turnover.synthesis supplies it, as
  runs.methylation does for KDM6A. What the fixed 0.05 U/T absorbs is
  the whole MSLN transcription, translation and ER import route, none
  of which this cell models; it is the replaceable number here, and a
  real MSLN Translation would take its place and this line would go.

Suggested comparison, once runs are enabled again: hold golgi_furin at
its 0.5 U start and raise the apposed site pool from 0 to 1 U, reading
free surface mesothelin, the bond and the released MPF; then repeat at
golgi_furin zero, which should leave the precursor accumulating, the
mature pool empty and the bond at zero however much MUC16 is presented.
That separates the site-making step from the binding step. Nothing here
predicts adhesion strength, migration or any disease behaviour.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SiteExposure(Component):
    """The convertase cuts the precursor and the MUC16 contact appears."""

    source = (
        "Measured, PMID 22787150 (Ma 2012, crystal structure of the "
        "mesothelin fragment): the CA125/MUC16 contact sits on a "
        "64-residue stretch at the N-terminus of the mature chain, "
        "residues 296-359. Measured, long-established in the same "
        "entry's processing: a furin-type convertase cuts pro-MSLN at "
        "Arg295, releasing the 31 kDa megakaryocyte-potentiating "
        "factor and leaving the 40 kDa GPI-anchored form that carries "
        "that stretch at its new N-terminus. So the cut creates the "
        "binding site, which is why this step is upstream of the bond "
        "rather than beside it. Borrowed: the 1/(U T) activity of "
        "l06_cdh1_cleavage.GolgiProdomainRemoval, so this substrate "
        "and the cadherin prodomain are cut on equal assumed terms; no "
        "kcat or Km for pro-MSLN was found, so none is taken. The "
        "enzyme is read and retained through every event, and the "
        "hydrolysis water is buffered. One MPF leaves per cut, which "
        "is the stoichiometry the single cut site gives."
    )
    convertase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(
        rate=activity * convertase * precursor,
        per_cycle=[spend(1, precursor), form(1, mature), form(1, fragment)],
        publish_extent=True,
    )


class AnchorDelivery(Component):
    """The cut form reaches the surface with its site still free."""

    source = (
        "Assumed, no measured transit time for MSLN was found: a 2/T "
        "first-order export, borrowed from the precursor-access rate "
        "l06_cdh1_cleavage uses for the same trans-Golgi compartment, "
        "so cleaved mesothelin and cleaved cadherin leave on the same "
        "assumed schedule. What this one coefficient absorbs is the "
        "TGN-to-surface carrier step and the GPI anchor itself: no "
        "phosphatidylinositol is debited here, because the shared "
        "surface PI(4,5)P2 pool has many spenders and no allocation "
        "policy and adding one would move every consumer at once. The "
        "site is assumed to arrive free, i.e. nothing occupies it in "
        "transit, which is what the heterotypic geometry implies since "
        "this cell presents no MUC16 of its own."
    )
    mature: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    export = parameter(2 / T, nonnegative=True)
    deliver = cycle(
        rate=export * mature,
        per_cycle=[move(1, mature, anchored)],
        publish_extent=True,
    )


class BondFormation(Component):
    """Free mesothelin and an apposed MUC16 site make one adhesion bond."""

    source = (
        "Measured, PMID 14676194 (Rump 2004): CA125/MUC16 binding to "
        "mesothelin is what makes the two surfaces adhere, so the bond "
        "and not a signal is the product. Measured, PMID 17132170 "
        "(Gubbels 2006, flow cytometry on intact human cells): "
        "apparent Kd 5-10 nM, N-glycan dependent. Assumed: the "
        "0.2/(U T) association activity, a placeholder because no "
        "on-rate was found; the affinity enters through the release "
        "below as off = on * kd, so rescaling this number changes the "
        "timescale and not the equilibrium. Assumed: one bond per "
        "mesothelin per site, which understates the avidity of a "
        "tandem-repeat mucin and is why the partner pool is counted in "
        "sites rather than in MUC16 molecules."
    )
    anchored: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bond: Stock = reads_amount(U)
    on = parameter(0.2 / (U * T), nonnegative=True)
    bind = cycle(
        rate=on * anchored * site,
        per_cycle=[spend(1, anchored), spend(1, site), form(1, bond)],
        publish_extent=True,
    )


class BondRelease(Component):
    """The bond lets go and both partners come back free."""

    source = (
        "Measured as a ratio, PMID 17132170: apparent Kd 5-10 nM, "
        "taken at the tighter end as kd = 0.005 U with 1 U read as the "
        "micromolar scale these pools are declared on. The off-rate is "
        "on * kd rather than an independent number, so the one "
        "measurement in this chain sets the balance and the assumed "
        "on-rate sets only how fast that balance is reached. What this "
        "leaves out is any force dependence: an adhesion bond under "
        "load has a different lifetime, and no catch- or slip-bond "
        "measurement for this pair was found, so the release is "
        "modelled as load-free. Both partners return whole, since the "
        "interaction is non-covalent and nothing is cut."
    )
    bond: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    on = parameter(0.2 / (U * T), nonnegative=True)
    kd = parameter(0.005 * U, nonnegative=True)
    release = cycle(
        rate=on * kd * bond,
        per_cycle=[spend(1, bond), form(1, anchored), form(1, site)],
        publish_extent=True,
    )


# Declared and owned here. Nothing else in the cell names MSLN, MUC16,
# CA125 or mesothelin, so these six are new and this file is their only
# declaration, starting amount and policy.
precursor = cell.stock(cytosol, "er_pro_msln", U)
mature = cell.stock(cytosol, "tgn_mature_msln", U)
anchored = cell.stock(cytosol, "surface_msln_free", U)
fragment = cell.stock(cytosol, "released_msln_mpf", U)
site = cell.stock(cytosol, "apposed_muc16_glycan_sites", U)
bond = cell.stock(cytosol, "msln_muc16_bond", U)

parts: tuple[Component, ...] = (
    # Free surface mesothelin is drawn on by two components, bond
    # formation and the shedding loss, so it needs one allocation policy
    # and it belongs here with its declaration and start. The same
    # finite ceiling l12_myl1 and l06_cdh1_cleavage use, so a given
    # molecule cannot both enter a bond and be shed in one step.
    Access(pool=anchored).named("l02b_msln_surface_access"),
    # One owner for the precursor's supply. No Translation in this cell
    # makes MSLN, so effective synthesis stands in for the whole
    # transcription-to-ER route; see the header for what it absorbs.
    synthesis(precursor, 0.05 * U / T, source=(
        "Assumed effective ER input of pro-mesothelin, 0.05 U/T. No "
        "MSLN Translation exists in this cell and no measured MSLN "
        "synthesis rate was found, so this follows the shared "
        "effective-supply pattern of runs.methylation. Replaceable: a "
        "real MSLN Translation would own this and this line would go."
    )),
    SiteExposure(convertase=furin, precursor=precursor, mature=mature,
                 fragment=fragment).named("l02b_msln_site_exposure"),
    AnchorDelivery(mature=mature,
                   anchored=anchored).named("l02b_msln_anchor_delivery"),
    BondFormation(anchored=anchored, site=site,
                  bond=bond).named("l02b_msln_muc16_binding"),
    BondRelease(bond=bond, anchored=anchored,
                site=site).named("l02b_msln_muc16_release"),
    # One owner for surface loss. Borrowed 0.1/T house value for an
    # unprotected surface protein (l02_ptprf uses it for LAR). What the
    # single coefficient absorbs is both GPI-anchor shedding, which
    # releases soluble mesothelin, and ordinary internalisation; the
    # record distinguishes them but gives no rate for either, and the
    # shed material is not returned to any extracellular pool here. Only
    # the free form is lost: bound mesothelin is protected, which is an
    # assumption, not a measurement, and the simplest reading of a
    # surface held in a contact.
    degradation(anchored, 0.1 / T, source=(
        "Assumed 10 T mean life for free surface mesothelin only, "
        "borrowed from l02_ptprf. Shedding and internalisation are "
        "lumped into one coefficient; the bound form is assumed "
        "protected."
    )),
)
# Every stock in the flows above has a starting amount. The apposed
# MUC16 site pool is zero because this cell presents no MUC16 partner
# surface in the reference state, not because a measurement says zero;
# supplying it is the input a run varies. The protein pools start empty
# and fill from the synthesis above, so a run shows the precursor, the
# cut form and the surface form in sequence rather than at once.
start: dict[Stock, Quantity] = {
    precursor: 0 * U,
    mature: 0 * U,
    anchored: 0 * U,
    fragment: 0 * U,
    site: 0 * U,
    bond: 0 * U,
}
