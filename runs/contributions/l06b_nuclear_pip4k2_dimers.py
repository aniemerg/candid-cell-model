"""In the nucleus the beta subunit is the one that brings alpha in.

R-HSA-6811522, "PI5P is phosphorylated to PI(4,5)P2 by PIP4K2 dimers in
the nucleus", with PIP4K2A P48426, PIP4K2B P78356 and PIP4K2C Q8TBX8 as
the catalyst group and PMID 20583997 among its references. l06b_nuclear_pi5p
opened the nuclear PI5P pool and gave it an opposing kinase, but as a
single lumped beta cohort. The event says dimers and the packet asks to
check the stoichiometry, and here the dimer question is not a formality:
the nuclear reference is the paper on the alpha-beta pair, where beta is
what makes the pair nuclear and alpha is what makes it active. So in the
nucleus the composition of the dimer is the mechanism, not a detail.

The question in two parts. Enzyme and form: an alpha-beta heterodimer
carrying one active alpha site, assembled from a beta subunit that is
nuclear on its own and an alpha subunit that largely is not. The alpha
homodimer is deliberately absent from the nucleus here, which is the
cited result rather than an omission; the beta homodimer is present and
silent, so beta that pairs with itself is beta withheld from importing
alpha. Downstream, the product rejoins the nuclear PI(4,5)P2 pool that
TMEM55B draws on in l06b_nuclear_pi5p, so the two enzymes form the futile
cycle that holds nuclear PI5P at a level, and what this module changes is
how much catalyst that cycle has for a given amount of protein.

Evidence
- Bultsma, Keune and Divecha, Biochem J 430, 223 (2010), this event's
  PMID 20583997: PIP4K2B interacts with and modulates the nuclear
  localisation of the high-activity PIP4K2A isoform. Measured in human
  cells. Two facts are used: that the isoforms heterodimerise, and that
  the nuclear localisation of alpha depends on beta.
- Rao, Misra, Boronenkov, Anderson and Hurley, Cell 94, 829 (1998): the
  type II beta crystal structure is a homodimer, the measured basis for
  treating a dimer as the unit at all.
- l06b_pip4k2_dimers, built for the plasma-membrane cohort, owns the
  pairing components and the reasoning about the alpha-over-beta activity
  difference, including why the beta homodimer is treated as silent rather
  than given a number this slot cannot source. Both of its classes and
  l06b_nuclear_pi5p's transfer class are imported here unchanged, so the
  pairing and the transfer each have one definition in the cell.
- Packet copy numbers, Niu et al., PMID 35579278, EV2 Tab3: PIP4K2A 2.44e4
  and PIP4K2C 3.56e4 copies per cell in primary human hepatocytes. Context
  only, as in the surface module: totals, not nuclear fractions, and not
  resolved into subunit against dimer. No starting amount comes from them.

Measured, borrowed, assumed
- Measured: that the isoforms heterodimerise and that beta carries alpha
  into the nucleus.
- Borrowed: the 0.25/(U T) pairing scale and 20 T dimer residence from
  l06b_pip4k2_dimers; the transfer equation and its constants from
  l10_pip4k2a through l06b_nuclear_pi5p; the 20 T subunit lifetime of this
  kinase family.
- Derived rather than assumed: one working site per alpha subunit, so the
  heterodimer runs at l10_pip4k2a's 1/T per active unit and needs no
  separate fitted rate.
- Assumed: a nuclear free alpha pool of 0.5 U with a balanced supply,
  half the beta cohort, standing for alpha that beta has already imported
  and that is not yet paired. This is the value with the least behind it,
  since the cited work gives a dependence and not an amount, and it is the
  first to replace. Also assumed, following the surface module: no
  preference between pairing with beta and with another alpha, which here
  means the same constant is used for the heterodimer and the beta
  homodimer.
- Left out with a reason, not by oversight: the alpha homodimer. Alpha is
  poorly nuclear without beta, so an alpha-alpha species in the nucleus
  would contradict the result this module is built on. If a nuclear alpha
  import route is ever added, that species belongs here too, with two
  active sites, as the surface module gives it. PIP4K2C is also left out,
  as there: it is in the catalyst group and abundant, but nothing here
  says which nuclear dimers it joins.

Material and what another component sees
Two subunits per dimer, both returned on dissociation; only the free
subunits are retired, so assembled enzyme is protected. Beta is one pool
with two fates, and that is the behaviour to run: beta that pairs with
beta is silent and also unavailable to import alpha, so adding beta past
the point where alpha runs out lowers the nuclear activity per unit of
protein. Each transfer spends one ATP for one ADP from the shared pool and
moves one backbone from nuclear PI5P to nuclear PI(4,5)P2, both under the
policies l06b_nuclear_pi5p declares, so this kinase and TMEM55B contend
for the two ends of the same cycle. Nuclear PI5P is zero until that
module's phosphatase pulse is supplied, so the branch is silent by default.

Comparison, once execution returns: with a nuclear PI(4,5)P2 pulse and a
TMEM55B cohort supplied, sweep free beta at fixed alpha and follow the
heterodimer, the beta homodimer, free alpha, nuclear PI5P, nuclear
PI(4,5)P2 and the ATP debit. The expectation to test is that activity
peaks where beta matches alpha and falls as beta takes itself out of
circulation, the opposite of what a lumped cohort predicts.

Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06b_nuclear_pi5p import NuclearFourTransfer, bis, five, kinase as beta
from runs.contributions.l06b_pip4k2_dimers import HomodimerPairing, SubunitPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


# The nuclear alpha subunit and the two dimers beta can form. Beta itself,
# both lipid pools and their policies stay with l06b_nuclear_pi5p.
alpha = cell.stock(nucleus, "nuclear_free_pip4k2a", U)
hetero = cell.stock(nucleus, "nuclear_pip4k2a_pip4k2b", U)
homo_b = cell.stock(nucleus, "nuclear_pip4k2b_homodimer", U)
parts: tuple[Component, ...] = (
    SubunitPairing(first=alpha, second=beta,
                   dimer=hetero).named("l06b_nuclear_pip4k2ab_pairing"),
    HomodimerPairing(subunit=beta, dimer=homo_b).named("l06b_nuclear_pip4k2b_homodimer_pairing"),
    # One alpha site per heterodimer, so l10_pip4k2a's 1/T per active unit
    # applies unchanged. The beta homodimer carries no transfer component.
    NuclearFourTransfer(enzyme=hetero, substrate=five, product=bis, atp=atp_c,
                        adp=adp_c).named("l06b_nuclear_pip4k2ab_transfer"),
    # Free alpha feeds the heterodimer and its own loss.
    Access(pool=alpha).named("l06b_nuclear_free_pip4k2a_access"),
    synthesis(alpha, 0.025 * U / T, source=(
        "Assume a nuclear alpha pool balanced at 0.5 U, half the beta "
        "cohort, standing for alpha already imported by beta. PMID "
        "20583997 gives the dependence, not the amount."
    )),
    degradation(alpha, 0.05 / T, source=(
        "Borrow the 20 T active lifetime of this kinase family. Loss "
        "applies to the free subunit only; dimers are protected."
    )),
)
start: dict[Stock, Quantity] = {alpha: 0.5 * U, hetero: 0 * U, homo_b: 0 * U}
