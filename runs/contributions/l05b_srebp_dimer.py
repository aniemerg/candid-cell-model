"""Solution-phase SREBP dimerization in the nucleus, ahead of SRE capture.

R-HSA-2065549 (Reactome human release 99, "SREBP1A,1C,2 binds
SREBP1A,1C,2 forming dimers", event reference PMID:11283257, read as
data from the queue packet). The mature N-terminal bHLH-LZ fragment is
a dimer before it reaches an SRE; the leucine zipper interface, not the
DNA, is what pairs the two chains.

What the cell already contains, and what this deepens. The existing SRE
modules take dimerization for granted: `LdlrBinding` in
runs.contributions.l07_srebp1_release spends two monomers per occupied
site with the note "Assume rapid dimerization on capture", and every
promoter that reuses it (LDLR here, PCSK9 in l07_srebp2, LSS, DHCR7,
GGPS1, FDFT1, IDI1, HMGCR, ELOVL6 ...) inherits that assumption. That
approximation hides the free partner entirely. Here the pairing is a
reaction of its own, drawing on the two existing nuclear monomer pools
`mature_srebp1` (owned by l07_srebp1_release) and `mature_srebp2`
(owned by l07_srebp2).

Which free partner becomes limiting. Free mature SREBP2 monomer. It is
the input to the cholesterogenic SRE promoters and it is also consumed
by its own homodimer and by the SREBP1:SREBP2 pair, so two solution
reactions and every SRE now compete for the same chains. The competing
reactions that see the change are the `LdlrBinding` instances on
`ldlr_sre`, `pcsk9_sre` and the sterol-gene SREs: each needs the square
of the free monomer, so sequestering chains into solution dimers lowers
occupancy, and through the existing MNT templates lowers LDLR, PCSK9 and
sterol-enzyme message. The monomer pools already carry one share policy
each in their owners' files (`mature_srebp1_access`,
`mature_srebp2_access`); this file adds no second policy for them.

Where the dimers go. Nuclear SREBP is short-lived and is cleared by
SCF-FBW7 after priming phosphorylation (Sundqvist et al., "Control of
lipid metabolism by phosphorylation-dependent degradation of the SREBP
family of transcription factors", Cell Metabolism 2005, in human and
mammalian cell lines; mechanism borrowed, rate assumed). The dimers are
therefore tagged by the nuclear SCF-FBW7 stock that l09_b56a owns and
l09_fbxw7 already shares for cyclin E1, MYC and NOTCH1, drawing on the
same precharged ubiquitin donor and the same nuclear proteasome slots.
That is the second thing another component sees: a new client competing
for ligase, donor and slots. The priming kinase step is lumped into the
tagging coefficient; the monomers keep their own first-order nuclear
loss in their owners' files, so no loss is double counted here.

Measured, borrowed, assumed. Measured: nothing new. Borrowed: the
tagging, delivery and processing laws and their coefficients from
l09_spop / l09_turnover / l09_erad; the nuclear ligase, donor and slot
stocks. Assumed: both association coefficients and both dissociation
coefficients. No dissociation constant for the human bHLH-LZ pair is
used here, so 1/(U T) association with 0.5/T release is an illustrative
unit-scale placeholder matching the other reversible nuclear pairings in
this cell; it sets how much of the mature pool sits as free dimer and is
the first number to replace with a measured Kd. The heterodimer is
permitted by the Reactome generic set but is not quantified there, so it
carries a quarter of the homodimer coefficient and twice the release
rate, i.e. a deliberately minor channel rather than an equal one. This
branch is an illustrative run, not a prediction of nuclear SREBP
occupancy.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l09_b56a import ligase
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_spop import Tagging, nuclear_donor, nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l07_srebp1_release import active as srebp1
from runs.contributions.l07_srebp2 import active as srebp2
from runs.nuclear_inventory import cell, nucleus


class Homodimerization(Component):
    """Reversible pairing of two identical mature SREBP chains."""

    source = (
        "R-HSA-2065549. Two chains in, one dimer out, both returned on "
        "release. Assumed 1/(U T) association and 2 T dimer residence, "
        "the unit scale used for reversible nuclear pairings in this "
        "cell; no measured bHLH-LZ Kd is applied."
    )
    monomer: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=association * monomer * monomer,
                 per_cycle=[spend(2, monomer), form(1, dimer)], publish_extent=True)
    split = cycle(rate=release * dimer,
                  per_cycle=[spend(1, dimer), form(2, monomer)], publish_extent=True)


class Heterodimerization(Component):
    """The SREBP1:SREBP2 pair of the same Reactome generic set."""

    source = (
        "R-HSA-2065549 lists the generic set against itself, so the mixed "
        "pair is permitted but unquantified. Assume a quarter of the "
        "homodimer association and half its residence, keeping it a minor "
        "channel that still withdraws one chain of each."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    association = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=association * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, dimer)],
                 publish_extent=True)
    split = cycle(rate=release * dimer,
                  per_cycle=[spend(1, dimer), form(1, first), form(1, second)],
                  publish_extent=True)


# Declared here and nowhere else: the three free nuclear dimer species
# and the disposal intermediates for them. The monomers, the SCF-FBW7
# ligase, the ubiquitin donor and the proteasome slots belong to other
# files and are only read and spent here.
homo1 = cell.stock(nucleus, "srebp1_homodimer", U)
homo2 = cell.stock(nucleus, "srebp2_homodimer", U)
hetero = cell.stock(nucleus, "srebp1_srebp2_heterodimer", U)
tagged = cell.stock(nucleus, "tagged_srebp_dimer", U)
busy = cell.stock(nucleus, "proteasome_srebp_dimer", U)
products = cell.stock(nucleus, "srebp_dimer_peptide_equivalents", U)

parts: tuple[Component, ...] = (
    Homodimerization(monomer=srebp1, dimer=homo1).named("l05b_srebp1_homodimer"),
    Homodimerization(monomer=srebp2, dimer=homo2).named("l05b_srebp2_homodimer"),
    Heterodimerization(first=srebp1, second=srebp2, dimer=hetero).named("l05b_srebp_heterodimer"),
    # Each dimer is both a dissociation substrate and a ligase client, so
    # the three pools carry one share policy each, owned here.
    *(Access(pool=pool).named(name) for pool, name in (
        (homo1, "l05b_srebp1_homodimer_access"),
        (homo2, "l05b_srebp2_homodimer_access"),
        (hetero, "l05b_srebp_heterodimer_access"),
        (tagged, "l05b_tagged_srebp_dimer_access"),
    )),
    *(Tagging(ligase=ligase, donor=nuclear_donor, client=pool, tagged=tagged).named(name)
      for pool, name in (
          (homo1, "l05b_tag_srebp1_homodimer"),
          (homo2, "l05b_tag_srebp2_homodimer"),
          (hetero, "l05b_tag_srebp_heterodimer"),
      )),
    Delivery(extracted=tagged, available=nuclear_slots,
             occupied=busy).named("l05b_deliver_srebp_dimer"),
    Process(bound=busy, free=nuclear_slots,
            products=products).named("l05b_process_srebp_dimer"),
)
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (homo1, homo2, hetero, tagged, busy, products)
}
